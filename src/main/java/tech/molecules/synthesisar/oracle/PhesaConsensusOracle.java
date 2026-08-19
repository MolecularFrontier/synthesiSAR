package tech.molecules.synthesisar.oracle;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.ConformerSet;
import com.actelion.research.chem.conf.ConformerSetGenerator;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.chem.phesa.DescriptorHandlerShape;
import com.actelion.research.chem.phesa.PheSAMolecule;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Frozen-reference, deterministic-conformer PheSA consensus oracle. */
public final class PhesaConsensusOracle {
    private static final Map<String, Object> MMFF_OPTIONS = Map.of("dielectric constant", 4.0);

    private final long projectSeed;
    private final int candidateConformers;
    private final WorldSpec.Consensus consensus;
    private final List<ReferenceShape> references;
    private final Map<String, String> exactReferenceByIdcode;

    public PhesaConsensusOracle(
            long projectSeed,
            int candidateConformers,
            WorldSpec.Consensus consensus,
            Path ensembleSdf
    ) {
        if (candidateConformers <= 0) throw new IllegalArgumentException("candidateConformers must be > 0");
        if (consensus == null) throw new IllegalArgumentException("consensus is required");
        this.projectSeed = projectSeed;
        this.candidateConformers = candidateConformers;
        this.consensus = consensus;
        ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94SPLUS);
        this.references = loadReferences(ensembleSdf, candidateConformers);
        if (references.isEmpty()) throw new IllegalArgumentException("reference ensemble is empty: " + ensembleSdf);
        Map<String, String> exact = new LinkedHashMap<>();
        for (ReferenceShape reference : references) {
            if (reference.sourceSmiles() != null && !reference.sourceSmiles().isBlank()) {
                exact.put(OclChemistry.idcode(OclChemistry.parseSmiles(reference.sourceSmiles())), reference.id());
            }
        }
        this.exactReferenceByIdcode = Map.copyOf(exact);
    }

    public synchronized Score score(String smiles) {
        StereoMolecule molecule = OclChemistry.parseSmiles(smiles);
        String idcode = OclChemistry.idcode(molecule);
        String exactReference = exactReferenceByIdcode.get(idcode);
        if (exactReference != null
                && isWeightedConsensus(consensus)
                && consensus.meanWeight() == 0.0
                && consensus.geometricWeight() == 0.0) {
            return new Score(1.0, exactReference, Map.of(exactReference, 1.0));
        }

        PheSAMolecule candidate = descriptorForCandidate(molecule, idcode);
        DescriptorHandlerShape handler = descriptorHandler(candidateConformers);
        Map<String, Double> scores = new LinkedHashMap<>();
        String bestReference = null;
        double best = Double.NEGATIVE_INFINITY;
        for (ReferenceShape reference : references) {
            double similarity = handler.getSimilarity(reference.descriptor(), candidate);
            scores.put(reference.id(), similarity);
            if (similarity > best) {
                best = similarity;
                bestReference = reference.id();
            }
        }
        double aggregate = combine(new ArrayList<>(scores.values()), consensus);
        return new Score(aggregate, bestReference, Map.copyOf(scores));
    }

    static double combine(List<Double> scores, WorldSpec.Consensus consensus) {
        if (scores == null || scores.isEmpty()) throw new IllegalArgumentException("scores are required");
        if ("ranked_bridge".equals(consensus.type())) return combineRankedBridge(scores, consensus);

        double mean = scores.stream().mapToDouble(Double::doubleValue).average().orElseThrow();
        double logSum = 0;
        double best = Double.NEGATIVE_INFINITY;
        for (double score : scores) {
            logSum += Math.log(Math.max(consensus.epsilon(), score));
            best = Math.max(best, score);
        }
        double geometric = Math.exp(logSum / scores.size());
        double weight = consensus.meanWeight()
                + consensus.geometricWeight()
                + consensus.bestMatchWeight();
        return (consensus.meanWeight() * mean
                + consensus.geometricWeight() * geometric
                + consensus.bestMatchWeight() * best) / weight;
    }

    private static double combineRankedBridge(List<Double> scores, WorldSpec.Consensus consensus) {
        List<Double> ranked = scores.stream().sorted(Comparator.reverseOrder()).toList();
        int maximumRank = consensus.linear().stream().mapToInt(WorldSpec.RankWeight::rank).max().orElse(0);
        maximumRank = Math.max(maximumRank,
                consensus.bridge().ranks().stream().mapToInt(Integer::intValue).max().orElse(0));
        if (ranked.size() < maximumRank) {
            throw new IllegalArgumentException(
                    "ranked_bridge requires at least " + maximumRank + " reference scores, got " + ranked.size());
        }

        double linear = 0.0;
        for (WorldSpec.RankWeight term : consensus.linear()) {
            linear += term.weight() * cappedRank(ranked, term.rank(), consensus.similarityCap());
        }

        WorldSpec.Bridge bridge = consensus.bridge();
        double thresholdPower = Math.pow(bridge.threshold(), bridge.exponent());
        double bridgeSum = 0.0;
        for (int rank : bridge.ranks()) {
            double score = cappedRank(ranked, rank, consensus.similarityCap());
            bridgeSum += Math.max(0.0, Math.pow(score, bridge.exponent()) - thresholdPower);
        }
        return linear + Math.min(bridge.maxContribution(), bridge.weight() * bridgeSum);
    }

    private static double cappedRank(List<Double> ranked, int oneBasedRank, double cap) {
        return Math.min(cap, ranked.get(oneBasedRank - 1));
    }

    private static boolean isWeightedConsensus(WorldSpec.Consensus consensus) {
        return consensus.type() == null || "weighted".equals(consensus.type());
    }

    private PheSAMolecule descriptorForCandidate(StereoMolecule molecule, String idcode) {
        long seed = DeterministicNoise.stableLong(projectSeed, "phesa-conformers", idcode);
        ConformerSetGenerator generator = new ConformerSetGenerator(
                candidateConformers,
                org.openmolecules.chem.conf.gen.ConformerGenerator.STRATEGY_LIKELY_RANDOM,
                true,
                seed);
        List<RankedConformer> ranked = new ArrayList<>();
        for (Conformer conformer : generator.generateConformerSet(molecule)) {
            StereoMolecule conformerMolecule = conformer.toMolecule(null);
            ForceFieldMMFF94 forceField = new ForceFieldMMFF94(
                    conformerMolecule, ForceFieldMMFF94.MMFF94SPLUS, MMFF_OPTIONS);
            ranked.add(new RankedConformer(conformerMolecule, forceField.getTotalEnergy()));
        }
        if (ranked.isEmpty()) throw new IllegalStateException("OCL generated no conformers for candidate");
        ranked.sort(Comparator.comparingDouble(RankedConformer::energy));
        ConformerSet conformers = new ConformerSet();
        for (RankedConformer conformer : ranked) conformers.add(new Conformer(conformer.molecule()));
        PheSAMolecule descriptor = descriptorHandler(candidateConformers).createDescriptor(conformers);
        if (descriptor == DescriptorHandlerShape.FAILED_OBJECT || descriptor.getVolumes().isEmpty()) {
            throw new IllegalStateException("PheSA descriptor generation failed for candidate");
        }
        return descriptor;
    }

    private static List<ReferenceShape> loadReferences(Path path, int maximumConformers) {
        String[] fields = {"SYNTHESISAR_REFERENCE_ID", "SOURCE_SMILES"};
        SDFileParser parser = new SDFileParser(path.toFile(), fields);
        Map<String, ReferenceGroup> groups = new LinkedHashMap<>();
        while (parser.next()) {
            String id = parser.getFieldData(0);
            if (id == null || id.isBlank()) throw new IllegalArgumentException("reference record has no ID: " + path);
            ReferenceGroup group = groups.computeIfAbsent(
                    id, ignored -> new ReferenceGroup(parser.getFieldData(1), new ConformerSet()));
            if (group.conformers().size() < maximumConformers) {
                group.conformers().add(new Conformer(parser.getMolecule()));
            }
        }
        DescriptorHandlerShape handler = descriptorHandler(maximumConformers);
        List<ReferenceShape> result = new ArrayList<>();
        for (var entry : groups.entrySet()) {
            PheSAMolecule descriptor = handler.createDescriptor(entry.getValue().conformers());
            if (descriptor == DescriptorHandlerShape.FAILED_OBJECT || descriptor.getVolumes().isEmpty()) {
                throw new IllegalArgumentException("PheSA descriptor failed for reference " + entry.getKey());
            }
            result.add(new ReferenceShape(
                    entry.getKey(), entry.getValue().sourceSmiles(), descriptor));
        }
        return List.copyOf(result);
    }

    private static DescriptorHandlerShape descriptorHandler(int maximumConformers) {
        return new DescriptorHandlerShape(maximumConformers, 0.5);
    }

    public record Score(double aggregateValue, String bestReferenceId, Map<String, Double> referenceScores) {}

    private record ReferenceGroup(String sourceSmiles, ConformerSet conformers) {}

    private record ReferenceShape(String id, String sourceSmiles, PheSAMolecule descriptor) {}

    private record RankedConformer(StereoMolecule molecule, double energy) {}
}
