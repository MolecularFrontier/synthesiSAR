package tech.molecules.synthesisar.world;

import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldLoader;
import tech.molecules.synthesisar.config.WorldSpec;
import tech.molecules.synthesisar.formula.Expression;
import tech.molecules.synthesisar.oracle.DeterministicNoise;
import tech.molecules.synthesisar.oracle.LocalRandomField;
import tech.molecules.synthesisar.oracle.PhesaConsensusOracle;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Consumer;

/** Materializes hidden truth and initial public state from a validated world.yaml. */
public final class WorldGenerator {
    private static final int CALIBRATION_SAMPLES = 5_000;
    private static final int RUNTIME_PHESA_CONFORMERS = 16;

    private final Consumer<String> progress;

    public WorldGenerator(Consumer<String> progress) {
        this.progress = progress == null ? ignored -> {} : progress;
    }

    public GenerationResult generate(Path inputPath) throws IOException {
        return generate(inputPath, false);
    }

    public GenerationResult generate(Path inputPath, boolean overwrite) throws IOException {
        Path worldPath = inputPath.toAbsolutePath().normalize();
        WorldSpec world = new WorldLoader().load(worldPath);
        Path projectDirectory = worldPath.getParent();
        Path hiddenDirectory = projectDirectory.resolve("hidden");
        Path stateDirectory = projectDirectory.resolve("state");
        Path resolvedPath = hiddenDirectory.resolve("world.resolved.yaml");
        if (!overwrite && (Files.exists(resolvedPath) || Files.exists(stateDirectory.resolve("project.json")))) {
            throw new IOException("world already exists; use generate --force for an intentional rebuild: " + projectDirectory);
        }
        Files.createDirectories(hiddenDirectory);

        Path source = resolve(projectDirectory, world.chemicalSpace().source());
        Path primaryReferences = resolve(projectDirectory, world.potencyOracle().references().file());
        Path ensembleReferences = resolve(projectDirectory, world.potencyOracle().references().ensembleFile());
        requireRegularFile(source, "chemical-space source");
        requireRegularFile(primaryReferences, "primary PheSA references");
        requireRegularFile(ensembleReferences, "PheSA reference ensemble");

        WorldSpec.Anchors anchorSpec = world.chemicalSpace().anchors();
        boolean diversity = anchorSpec.diversitySelection() == null
                || anchorSpec.diversitySelection().enabled();
        progress.accept("Selecting " + anchorSpec.count() + " anchors from " + source.getFileName());
        AnchorSelector selector = new AnchorSelector(
                anchorSpec.count(), anchorSpec.candidateCountPerStart(), diversity);
        AnchorSelector.SelectionResult selection = selector.select(
                source,
                world.startingCompounds(),
                status -> progress.accept(String.format(Locale.ROOT,
                        "ChEMBL rows %,d; eligible %,d; invalid %,d",
                        status.rowsRead(), status.eligibleRows(), status.invalidRows())));

        Map<String, WorldSpec.HiddenField> fields = hiddenFields(world);
        List<AnchorRecord> anchors = assignRandomValues(
                selection.anchors(), fields.keySet(), world.project().seed());

        progress.accept("Calibrating " + fields.size() + " hidden fields on "
                + Math.min(CALIBRATION_SAMPLES, anchors.size()) + " anchor queries");
        Map<String, HiddenFieldCalibrator.Calibration> calibrations =
                HiddenFieldCalibrator.calibrate(anchors, fields, CALIBRATION_SAMPLES);

        Path anchorFile = hiddenDirectory.resolve("anchors.tsv.gz");
        progress.accept("Writing frozen anchor store");
        AnchorStore.write(anchorFile, anchors, new ArrayList<>(fields.keySet()));

        progress.accept("Loading frozen PheSA reference ensembles");
        PhesaConsensusOracle phesa = new PhesaConsensusOracle(
                world.project().seed(),
                RUNTIME_PHESA_CONFORMERS,
                world.potencyOracle().consensus(),
                ensembleReferences);

        List<InitialTruth> initialTruth = initialPotencyTruth(
                world, anchors, fields.get("potency"), calibrations.get("potency"), phesa);
        List<PublicStateWriter.InitialMeasurement> publicMeasurements = initialTruth.stream()
                .map(truth -> new PublicStateWriter.InitialMeasurement(
                        truth.measurementId(),
                        truth.compoundId(),
                        "potency",
                        "potency",
                        truth.observedValue(),
                        "pIC50",
                        world.project().startDate().toString()))
                .toList();
        PublicStateWriter.write(stateDirectory, world, publicMeasurements);

        Map<String, Object> resolved = resolvedWorld(
                worldPath, source, primaryReferences, ensembleReferences, anchorFile,
                world, selection, fields, calibrations, initialTruth);
        GeneratedFiles.writeYaml(resolvedPath, resolved);
        progress.accept("World generated: " + resolvedPath);

        return new GenerationResult(
                projectDirectory,
                resolvedPath,
                anchorFile,
                stateDirectory,
                anchors.size(),
                publicMeasurements.size());
    }

    private static Map<String, WorldSpec.HiddenField> hiddenFields(WorldSpec world) {
        Map<String, WorldSpec.HiddenField> fields = new LinkedHashMap<>();
        if (world.potencyOracle().hiddenField() != null) {
            fields.put("potency", world.potencyOracle().hiddenField());
        }
        for (var entry : world.endpoints().entrySet()) {
            if (entry.getValue().hiddenField() != null) {
                fields.put(entry.getKey(), entry.getValue().hiddenField());
            }
        }
        return fields;
    }

    private static List<AnchorRecord> assignRandomValues(
            List<AnchorRecord> anchors,
            Iterable<String> fields,
            long projectSeed
    ) {
        List<AnchorRecord> result = new ArrayList<>(anchors.size());
        for (AnchorRecord anchor : anchors) {
            Map<String, Double> values = new LinkedHashMap<>();
            for (String field : fields) {
                values.put(field, DeterministicNoise.gaussian(projectSeed, field, anchor.anchorId()));
            }
            result.add(anchor.withRandomValues(values));
        }
        return List.copyOf(result);
    }

    private static List<InitialTruth> initialPotencyTruth(
            WorldSpec world,
            List<AnchorRecord> anchors,
            WorldSpec.HiddenField potencyField,
            HiddenFieldCalibrator.Calibration calibration,
            PhesaConsensusOracle phesa
    ) {
        if (potencyField == null || calibration == null) {
            throw new IllegalArgumentException("potency hidden field and calibration are required");
        }
        List<LocalRandomField.Anchor> potencyAnchors = anchors.stream()
                .map(anchor -> new LocalRandomField.Anchor(
                        anchor.anchorId(),
                        anchor.fingerprint(),
                        anchor.randomValues().get("potency")))
                .toList();
        LocalRandomField randomField = new LocalRandomField(
                potencyAnchors,
                potencyField.neighbors(),
                potencyField.kernelWidth(),
                calibration.mean(),
                calibration.standardDeviation(),
                potencyField.amplitude());
        WorldSpec.Assay assay = world.assays().get("potency");
        if (assay == null) throw new IllegalArgumentException("a potency assay is required");

        List<InitialTruth> truth = new ArrayList<>();
        int index = 1;
        for (WorldSpec.StartingCompound compound : world.startingCompounds()) {
            PhesaConsensusOracle.Score score = phesa.score(compound.smiles());
            long[] fingerprint = OclChemistry.fingerprint(OclChemistry.parseSmiles(compound.smiles()));
            double baseValue = transformPotency(world.potencyOracle().transform(), score.aggregateValue());
            double fieldContribution = randomField.contribution(fingerprint);
            double trueValue = baseValue + fieldContribution;
            double noise = assay.noiseSd() * DeterministicNoise.gaussian(
                    world.project().seed(), "assay:potency", compound.id() + ":1");
            double observed = trueValue + noise;
            truth.add(new InitialTruth(
                    String.format(Locale.ROOT, "MEAS-%06d", index++),
                    compound.id(),
                    score.aggregateValue(),
                    score.bestReferenceId(),
                    baseValue,
                    fieldContribution,
                    trueValue,
                    noise,
                    observed));
        }
        return List.copyOf(truth);
    }

    private static double transformPotency(WorldSpec.Transform transform, double consensusValue) {
        if (transform.intercept() != null) return transform.intercept() + consensusValue;
        return Expression.compile(transform.expression()).evaluate(Map.of("score", consensusValue));
    }

    private static Map<String, Object> resolvedWorld(
            Path worldPath,
            Path source,
            Path primaryReferences,
            Path ensembleReferences,
            Path anchorFile,
            WorldSpec world,
            AnchorSelector.SelectionResult selection,
            Map<String, WorldSpec.HiddenField> fields,
            Map<String, HiddenFieldCalibrator.Calibration> calibrations,
            List<InitialTruth> initialTruth
    ) throws IOException {
        Map<String, Object> resolved = new LinkedHashMap<>();
        resolved.put("synthesisar_version", world.synthesisarVersion());
        resolved.put("generator_schema", "world-builder-v0.1");
        resolved.put("project", orderedMap(
                "name", world.project().name(),
                "seed", world.project().seed(),
                "start_date", world.project().startDate().toString()));
        resolved.put("input", orderedMap(
                "world_file", worldPath.getFileName().toString(),
                "world_sha256", GeneratedFiles.sha256(worldPath),
                "chemical_space_source", world.chemicalSpace().source(),
                "chemical_space_sha256", GeneratedFiles.sha256(source)));

        Map<String, Object> anchors = new LinkedHashMap<>();
        anchors.put("file", anchorFile.getFileName().toString());
        anchors.put("sha256", GeneratedFiles.sha256(anchorFile));
        anchors.put("format", "synthesisar-anchor-tsv-gzip-v1");
        anchors.put("count", selection.anchors().size());
        anchors.put("source_rows", selection.rowsRead());
        anchors.put("eligible_source_rows", selection.eligibleRows());
        anchors.put("invalid_source_rows", selection.invalidRows());
        anchors.put("neighborhood_candidates", selection.neighborhoodCandidates());
        anchors.put("selection", "balanced_murcko_scaffold_round_robin");
        anchors.put("anchors_per_starting_compound", selection.anchorsPerStartingCompound());
        resolved.put("anchors", anchors);

        Map<String, Object> hiddenFields = new LinkedHashMap<>();
        for (var entry : fields.entrySet()) {
            WorldSpec.HiddenField field = entry.getValue();
            HiddenFieldCalibrator.Calibration calibration = calibrations.get(entry.getKey());
            Map<String, Object> details = new LinkedHashMap<>();
            details.put("amplitude", field.amplitude());
            details.put("neighbors", field.neighbors());
            details.put("kernel_width", field.kernelWidth());
            details.put("calibration_mean", calibration.mean());
            details.put("calibration_sd", calibration.standardDeviation());
            details.put("calibration_samples", calibration.samples());
            details.put("noise_key", entry.getKey());
            hiddenFields.put(entry.getKey(), details);
        }
        resolved.put("hidden_fields", hiddenFields);

        Map<String, Object> potency = new LinkedHashMap<>();
        potency.put("type", world.potencyOracle().type());
        potency.put("primary_references", orderedMap(
                "file", primaryReferences.getFileName().toString(),
                "sha256", GeneratedFiles.sha256(primaryReferences)));
        potency.put("reference_ensemble", orderedMap(
                "file", ensembleReferences.getFileName().toString(),
                "sha256", GeneratedFiles.sha256(ensembleReferences)));
        potency.put("candidate_conformers", RUNTIME_PHESA_CONFORMERS);
        potency.put("consensus", world.potencyOracle().consensus());
        potency.put("transform", world.potencyOracle().transform());
        resolved.put("potency_oracle", potency);

        resolved.put("starting_compounds", world.startingCompounds());
        resolved.put("endpoints", world.endpoints());
        resolved.put("assays", world.assays());
        resolved.put("synthesis", world.synthesis());
        resolved.put("project_goal", world.projectGoal());
        resolved.put("offtargets", List.of());
        resolved.put("initial_truth", initialTruth);
        resolved.put("public_state", orderedMap(
                "directory", "../state",
                "initial_compounds", world.startingCompounds().size(),
                "initial_measurements", initialTruth.size()));
        return resolved;
    }

    private static Map<String, Object> orderedMap(Object... keysAndValues) {
        if (keysAndValues.length % 2 != 0) throw new IllegalArgumentException("key/value pairs are required");
        Map<String, Object> result = new LinkedHashMap<>();
        for (int i = 0; i < keysAndValues.length; i += 2) {
            result.put((String) keysAndValues[i], keysAndValues[i + 1]);
        }
        return result;
    }

    private static Path resolve(Path projectDirectory, String configuredPath) {
        Path path = Path.of(configuredPath);
        return (path.isAbsolute() ? path : projectDirectory.resolve(path)).normalize().toAbsolutePath();
    }

    private static void requireRegularFile(Path path, String description) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException(description + " does not exist: " + path);
    }

    private record InitialTruth(
            String measurementId,
            String compoundId,
            double consensusValue,
            String bestReferenceId,
            double baseValue,
            double hiddenFieldContribution,
            double trueValue,
            double assayNoise,
            double observedValue
    ) {}

    public record GenerationResult(
            Path projectDirectory,
            Path resolvedWorld,
            Path anchorFile,
            Path stateDirectory,
            int anchorCount,
            int initialMeasurementCount
    ) {}
}
