package tech.molecules.synthesisar.world;

import com.actelion.research.chem.IDCodeParser;
import com.actelion.research.chem.ScaffoldHelper;
import com.actelion.research.chem.StereoMolecule;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.TreeMap;
import java.util.function.Consumer;
import java.util.zip.GZIPInputStream;

/**
 * Streams a ChEMBL TSV pool, retains the nearest neighborhood of every starting
 * hit, de-duplicates structures, then selects scaffold-diverse balanced quotas.
 */
public final class AnchorSelector {
    private final int anchorCount;
    private final int candidatesPerStart;
    private final boolean diversityEnabled;

    public AnchorSelector(int anchorCount, int candidatesPerStart, boolean diversityEnabled) {
        if (anchorCount <= 0) throw new IllegalArgumentException("anchorCount must be > 0");
        if (candidatesPerStart <= 0) throw new IllegalArgumentException("candidatesPerStart must be > 0");
        this.anchorCount = anchorCount;
        this.candidatesPerStart = candidatesPerStart;
        this.diversityEnabled = diversityEnabled;
    }

    public SelectionResult select(
            Path source,
            List<WorldSpec.StartingCompound> startingCompounds,
            Consumer<Progress> progress
    ) throws IOException {
        if (startingCompounds == null || startingCompounds.isEmpty()) {
            throw new IllegalArgumentException("starting compounds are required");
        }
        List<long[]> startingFingerprints = startingCompounds.stream()
                .map(WorldSpec.StartingCompound::smiles)
                .map(OclChemistry::parseSmiles)
                .map(OclChemistry::fingerprint)
                .toList();

        List<PriorityQueue<Candidate>> nearest = new ArrayList<>();
        for (int index = 0; index < startingCompounds.size(); index++) {
            final int startIndex = index;
            nearest.add(new PriorityQueue<>(weakestFirst(startIndex)));
        }

        long rows = 0;
        long eligible = 0;
        long invalid = 0;
        IDCodeParser parser = new IDCodeParser(false);
        try (BufferedReader reader = new BufferedReader(
                new java.io.InputStreamReader(
                        new GZIPInputStream(Files.newInputStream(source), 1 << 20),
                        StandardCharsets.UTF_8),
                1 << 20)) {
            String headerLine = reader.readLine();
            if (headerLine == null) throw new IOException("ChEMBL source is empty: " + source);
            Map<String, Integer> columns = columns(headerLine);
            int chemblIdColumn = required(columns, "chembl_id");
            int smilesColumn = required(columns, "chembl_smiles");
            int idcodeColumn = required(columns, "idcode");
            int fragmentsColumn = required(columns, "num_fragments");
            int qualityColumn = required(columns, "quality_flags");

            String line;
            while ((line = reader.readLine()) != null) {
                rows++;
                if (rows % 50_000 == 0 && progress != null) {
                    progress.accept(new Progress(rows, eligible, invalid));
                }
                String[] fields = line.split("\t", -1);
                if (!"1".equals(value(fields, fragmentsColumn)) || !value(fields, qualityColumn).isBlank()) continue;
                String chemblId = value(fields, chemblIdColumn);
                String sourceSmiles = value(fields, smilesColumn);
                String idcode = value(fields, idcodeColumn);
                if (chemblId.isBlank() || sourceSmiles.isBlank() || idcode.isBlank()) continue;
                try {
                    StereoMolecule molecule = parser.getCompactMolecule(idcode);
                    if (molecule == null || molecule.getAtoms() == 0) {
                        invalid++;
                        continue;
                    }
                    molecule.ensureHelperArrays(StereoMolecule.cHelperCIP);
                    long[] fingerprint = OclChemistry.fingerprint(molecule);
                    double[] similarities = new double[startingFingerprints.size()];
                    boolean retainedByAny = false;
                    for (int i = 0; i < similarities.length; i++) {
                        similarities[i] = OclChemistry.similarity(fingerprint, startingFingerprints.get(i));
                        PriorityQueue<Candidate> queue = nearest.get(i);
                        if (queue.size() < candidatesPerStart
                                || similarities[i] > queue.peek().similarityTo(i)) {
                            retainedByAny = true;
                        }
                    }
                    eligible++;
                    if (!retainedByAny) continue;

                    Candidate candidate = new Candidate(
                            chemblId,
                            OclChemistry.canonicalSmiles(molecule),
                            idcode,
                            fingerprint,
                            similarities,
                            nearestIndex(similarities),
                            max(similarities),
                            null);
                    for (int i = 0; i < similarities.length; i++) {
                        PriorityQueue<Candidate> queue = nearest.get(i);
                        if (queue.size() < candidatesPerStart) {
                            queue.add(candidate);
                        } else if (similarities[i] > queue.peek().similarityTo(i)) {
                            queue.poll();
                            queue.add(candidate);
                        }
                    }
                } catch (RuntimeException e) {
                    invalid++;
                }
            }
        }
        if (progress != null) progress.accept(new Progress(rows, eligible, invalid));

        Map<String, Candidate> uniqueByIdcode = new HashMap<>();
        for (PriorityQueue<Candidate> queue : nearest) {
            for (Candidate candidate : queue) {
                uniqueByIdcode.merge(candidate.idcode(), candidate, AnchorSelector::prefer);
            }
        }
        if (uniqueByIdcode.size() < anchorCount) {
            throw new IllegalStateException("only " + uniqueByIdcode.size()
                    + " unique neighborhood candidates available for " + anchorCount + " anchors");
        }

        List<Candidate> candidates = new ArrayList<>(uniqueByIdcode.values().size());
        for (Candidate candidate : uniqueByIdcode.values()) {
            StereoMolecule molecule = parser.getCompactMolecule(candidate.idcode());
            molecule.ensureHelperArrays(StereoMolecule.cHelperRings);
            StereoMolecule scaffold = ScaffoldHelper.getMurckoScaffold(molecule, false);
            String scaffoldId = scaffold == null || scaffold.getAtoms() == 0
                    ? "ACYCLIC:" + fingerprintPrefix(candidate.fingerprint())
                    : OclChemistry.idcode(scaffold);
            candidates.add(candidate.withScaffold(scaffoldId));
        }

        List<Candidate> selected = balancedSelection(candidates, startingCompounds.size());
        List<AnchorRecord> anchors = new ArrayList<>(selected.size());
        for (int i = 0; i < selected.size(); i++) {
            Candidate candidate = selected.get(i);
            anchors.add(new AnchorRecord(
                    String.format(Locale.ROOT, "ANCHOR_%05d", i + 1),
                    candidate.chemblId(),
                    candidate.smiles(),
                    candidate.idcode(),
                    candidate.fingerprint(),
                    candidate.nearestStartingIndex(),
                    candidate.maxStartingSimilarity(),
                    candidate.scaffoldId(),
                    Map.of()));
        }
        int[] perStartingCompound = new int[startingCompounds.size()];
        for (Candidate candidate : selected) perStartingCompound[candidate.nearestStartingIndex()]++;
        return new SelectionResult(
                List.copyOf(anchors), rows, eligible, invalid,
                uniqueByIdcode.size(), perStartingCompound);
    }

    private List<Candidate> balancedSelection(List<Candidate> candidates, int startingCount) {
        List<List<Candidate>> partitions = new ArrayList<>();
        for (int i = 0; i < startingCount; i++) partitions.add(new ArrayList<>());
        for (Candidate candidate : candidates) partitions.get(candidate.nearestStartingIndex()).add(candidate);

        List<Candidate> selected = new ArrayList<>(anchorCount);
        Map<String, Boolean> used = new HashMap<>();
        int baseQuota = anchorCount / startingCount;
        int remainder = anchorCount % startingCount;
        for (int i = 0; i < startingCount; i++) {
            int quota = baseQuota + (i < remainder ? 1 : 0);
            for (Candidate candidate : diverseOrder(partitions.get(i))) {
                if (selected.size() >= anchorCount || quota == 0) break;
                if (used.putIfAbsent(candidate.idcode(), Boolean.TRUE) == null) {
                    selected.add(candidate);
                    quota--;
                }
            }
        }
        if (selected.size() < anchorCount) {
            for (Candidate candidate : diverseOrder(candidates)) {
                if (selected.size() >= anchorCount) break;
                if (used.putIfAbsent(candidate.idcode(), Boolean.TRUE) == null) selected.add(candidate);
            }
        }
        if (selected.size() != anchorCount) {
            throw new IllegalStateException("selected " + selected.size() + " rather than " + anchorCount + " anchors");
        }
        return selected;
    }

    private List<Candidate> diverseOrder(List<Candidate> candidates) {
        Comparator<Candidate> strongestFirst = Comparator
                .comparingDouble(Candidate::maxStartingSimilarity).reversed()
                .thenComparing(Candidate::chemblId);
        if (!diversityEnabled) return candidates.stream().sorted(strongestFirst).toList();

        Map<String, List<Candidate>> byScaffold = new TreeMap<>();
        for (Candidate candidate : candidates) {
            byScaffold.computeIfAbsent(candidate.scaffoldId(), ignored -> new ArrayList<>()).add(candidate);
        }
        for (List<Candidate> group : byScaffold.values()) group.sort(strongestFirst);
        List<List<Candidate>> groups = new ArrayList<>(byScaffold.values());
        groups.sort(Comparator
                .<List<Candidate>>comparingDouble(group -> group.get(0).maxStartingSimilarity())
                .reversed()
                .thenComparing(group -> group.get(0).scaffoldId()));

        List<Candidate> ordered = new ArrayList<>(candidates.size());
        for (int depth = 0; ordered.size() < candidates.size(); depth++) {
            boolean added = false;
            for (List<Candidate> group : groups) {
                if (depth < group.size()) {
                    ordered.add(group.get(depth));
                    added = true;
                }
            }
            if (!added) break;
        }
        return ordered;
    }

    private static Comparator<Candidate> weakestFirst(int startIndex) {
        return Comparator
                .comparingDouble((Candidate candidate) -> candidate.similarityTo(startIndex))
                .thenComparing(Candidate::chemblId, Comparator.reverseOrder());
    }

    private static Candidate prefer(Candidate first, Candidate second) {
        if (first.maxStartingSimilarity() > second.maxStartingSimilarity()) return first;
        if (second.maxStartingSimilarity() > first.maxStartingSimilarity()) return second;
        return first.chemblId().compareTo(second.chemblId()) <= 0 ? first : second;
    }

    private static int nearestIndex(double[] values) {
        int best = 0;
        for (int i = 1; i < values.length; i++) if (values[i] > values[best]) best = i;
        return best;
    }

    private static double max(double[] values) {
        double best = Double.NEGATIVE_INFINITY;
        for (double value : values) best = Math.max(best, value);
        return best;
    }

    private static String fingerprintPrefix(long[] fingerprint) {
        return String.format(Locale.ROOT, "%016x", fingerprint[0]).substring(0, 8);
    }

    private static Map<String, Integer> columns(String header) {
        String[] names = header.split("\t", -1);
        Map<String, Integer> result = new LinkedHashMap<>();
        for (int i = 0; i < names.length; i++) result.put(names[i], i);
        return result;
    }

    private static int required(Map<String, Integer> columns, String name) throws IOException {
        Integer index = columns.get(name);
        if (index == null) throw new IOException("ChEMBL source is missing required column: " + name);
        return index;
    }

    private static String value(String[] values, int index) {
        return index < values.length ? values[index] : "";
    }

    private record Candidate(
            String chemblId,
            String smiles,
            String idcode,
            long[] fingerprint,
            double[] similarities,
            int nearestStartingIndex,
            double maxStartingSimilarity,
            String scaffoldId
    ) {
        private Candidate {
            fingerprint = fingerprint.clone();
            similarities = similarities.clone();
        }

        private double similarityTo(int index) {
            return similarities[index];
        }

        private Candidate withScaffold(String scaffold) {
            return new Candidate(
                    chemblId, smiles, idcode, fingerprint, similarities,
                    nearestStartingIndex, maxStartingSimilarity, scaffold);
        }
    }

    public record Progress(long rowsRead, long eligibleRows, long invalidRows) {}

    public record SelectionResult(
            List<AnchorRecord> anchors,
            long rowsRead,
            long eligibleRows,
            long invalidRows,
            int neighborhoodCandidates,
            int[] anchorsPerStartingCompound
    ) {
        public SelectionResult {
            anchors = List.copyOf(anchors);
            anchorsPerStartingCompound = anchorsPerStartingCompound.clone();
        }

        @Override
        public int[] anchorsPerStartingCompound() {
            return anchorsPerStartingCompound.clone();
        }
    }
}
