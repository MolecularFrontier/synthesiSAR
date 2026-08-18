package tech.molecules.synthesisar.cli;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.ConformerSetGenerator;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.io.SDFileWriter;
import com.fasterxml.jackson.annotation.JsonProperty;
import com.fasterxml.jackson.databind.DeserializationFeature;
import com.fasterxml.jackson.databind.PropertyNamingStrategies;
import com.fasterxml.jackson.databind.json.JsonMapper;
import com.fasterxml.jackson.dataformat.yaml.YAMLFactory;
import org.openmolecules.chem.conf.gen.ConformerGenerator;
import tech.molecules.synthesisar.chem.OclChemistry;

import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** Generates frozen, energy-ranked OpenChemLib 3D reference ensembles. */
public final class ReferenceConformerCli {
    private static final Map<String, Object> MMFF_OPTIONS = Map.of("dielectric constant", 4.0);

    private ReferenceConformerCli() {}

    public static void main(String[] args) throws Exception {
        if (args.length != 2) {
            System.err.println("Usage: ReferenceConformerCli <reference-selection.yaml> <output-directory>");
            System.exit(2);
        }
        Path specificationPath = Path.of(args[0]).toAbsolutePath().normalize();
        Path outputDirectory = Path.of(args[1]).toAbsolutePath().normalize();
        Selection selection = JsonMapper.builder(new YAMLFactory())
                .propertyNamingStrategy(PropertyNamingStrategies.SNAKE_CASE)
                .enable(DeserializationFeature.FAIL_ON_UNKNOWN_PROPERTIES)
                .build()
                .readValue(specificationPath.toFile(), Selection.class);
        validate(selection);
        Files.createDirectories(outputDirectory);
        ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94SPLUS);

        int targetCount = generateRole(selection, "target", selection.target(), outputDirectory,
                "target_refs.sdf", "target_conformers.sdf", 0);
        int offTargetCount = 0;
        if (!selection.offtarget1().isEmpty()) {
            offTargetCount = generateRole(selection, "offtarget_1", selection.offtarget1(), outputDirectory,
                    "offtarget_1_refs.sdf", "offtarget_1_conformers.sdf", selection.target().size());
        }
        System.out.printf(Locale.ROOT,
                "Generated %d target and %d off-target conformers in %s%n",
                targetCount, offTargetCount, outputDirectory);
    }

    private static int generateRole(
            Selection selection,
            String role,
            List<Reference> references,
            Path outputDirectory,
            String primaryFileName,
            String ensembleFileName,
            int seedOffset
    ) throws Exception {
        Path primaryTemp = Files.createTempFile(outputDirectory, primaryFileName, ".tmp");
        Path ensembleTemp = Files.createTempFile(outputDirectory, ensembleFileName, ".tmp");
        int totalConformers = 0;
        try (SDFileWriter primaryWriter = new SDFileWriter(primaryTemp.toFile());
             SDFileWriter ensembleWriter = new SDFileWriter(ensembleTemp.toFile())) {
            for (int referenceIndex = 0; referenceIndex < references.size(); referenceIndex++) {
                Reference reference = references.get(referenceIndex);
                long conformerSeed = selection.seed() + 1_000_003L * (seedOffset + referenceIndex + 1L);
                List<RankedConformer> conformers = generate(reference, selection, conformerSeed);
                if (conformers.isEmpty()) {
                    throw new IllegalStateException("OCL generated no conformers for " + reference.id());
                }
                int retained = Math.min(selection.retainedConformers(), conformers.size());
                for (int conformerIndex = 0; conformerIndex < retained; conformerIndex++) {
                    RankedConformer ranked = conformers.get(conformerIndex);
                    StereoMolecule molecule = ranked.molecule();
                    molecule.setName(reference.id() + "_CONF_" + String.format(Locale.ROOT, "%02d", conformerIndex + 1));
                    Map<String, String> properties = properties(
                            reference, role, conformerIndex + 1, ranked.energy(), conformerSeed, conformerIndex == 0);
                    ensembleWriter.writeMolecule(molecule, properties);
                    if (conformerIndex == 0) primaryWriter.writeMolecule(molecule, properties);
                    totalConformers++;
                }
                System.out.printf(Locale.ROOT, "%s: retained %d/%d conformers for %s (%s)%n",
                        role, retained, conformers.size(), reference.id(), reference.chemblId());
            }
        } catch (Exception e) {
            Files.deleteIfExists(primaryTemp);
            Files.deleteIfExists(ensembleTemp);
            throw e;
        }
        moveIntoPlace(primaryTemp, outputDirectory.resolve(primaryFileName));
        moveIntoPlace(ensembleTemp, outputDirectory.resolve(ensembleFileName));
        return totalConformers;
    }

    private static List<RankedConformer> generate(Reference reference, Selection selection, long seed) {
        StereoMolecule molecule = OclChemistry.parseSmiles(reference.smiles());
        ConformerSetGenerator generator = new ConformerSetGenerator(
                selection.generatedConformers(), ConformerGenerator.STRATEGY_LIKELY_RANDOM, true, seed);
        List<RankedConformer> ranked = new ArrayList<>();
        for (Conformer conformer : generator.generateConformerSet(molecule)) {
            StereoMolecule conformerMolecule = conformer.toMolecule(null);
            ForceFieldMMFF94 forceField = new ForceFieldMMFF94(
                    conformerMolecule, ForceFieldMMFF94.MMFF94SPLUS, MMFF_OPTIONS);
            ranked.add(new RankedConformer(conformerMolecule, forceField.getTotalEnergy()));
        }
        ranked.sort(Comparator.comparingDouble(RankedConformer::energy));
        return List.copyOf(ranked);
    }

    private static Map<String, String> properties(
            Reference reference,
            String role,
            int conformerIndex,
            double energy,
            long seed,
            boolean primary
    ) {
        Map<String, String> properties = new LinkedHashMap<>();
        properties.put("SYNTHESISAR_REFERENCE_ID", reference.id());
        properties.put("SYNTHESISAR_ROLE", role);
        properties.put("CHEMBL_ID", reference.chemblId());
        properties.put("SOURCE_SMILES", reference.smiles());
        properties.put("CONFORMER_INDEX", Integer.toString(conformerIndex));
        properties.put("PRIMARY_REFERENCE", Boolean.toString(primary));
        properties.put("GENERATION_SEED", Long.toString(seed));
        properties.put("FORCE_FIELD", "MMFF94S+");
        properties.put("MMFF94SPLUS_ENERGY", String.format(Locale.ROOT, "%.8f", energy));
        return properties;
    }

    private static void moveIntoPlace(Path temporary, Path destination) throws Exception {
        try {
            Files.move(temporary, destination, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
        } catch (java.nio.file.AtomicMoveNotSupportedException ignored) {
            Files.move(temporary, destination, StandardCopyOption.REPLACE_EXISTING);
        }
    }

    private static void validate(Selection selection) {
        List<String> problems = new ArrayList<>();
        if (selection.generatedConformers() <= 0) problems.add("generated_conformers must be > 0");
        if (selection.retainedConformers() <= 0) problems.add("retained_conformers must be > 0");
        if (selection.retainedConformers() > selection.generatedConformers()) {
            problems.add("retained_conformers must not exceed generated_conformers");
        }
        if (selection.target() == null || selection.target().isEmpty()) problems.add("at least one target reference is required");
        if (selection.offtarget1() == null) problems.add("offtarget_1 must be a list (use [] when disabled)");
        if (!problems.isEmpty()) throw new IllegalArgumentException(String.join("; ", problems));
    }

    public record Selection(
            long seed,
            @JsonProperty("generated_conformers") int generatedConformers,
            @JsonProperty("retained_conformers") int retainedConformers,
            List<Reference> target,
            @JsonProperty("offtarget_1") List<Reference> offtarget1
    ) {}

    public record Reference(String id, @JsonProperty("chembl_id") String chemblId, String smiles) {}

    private record RankedConformer(StereoMolecule molecule, double energy) {}
}
