package tech.molecules.synthesisar.world;

import com.fasterxml.jackson.databind.JsonNode;
import tech.molecules.synthesisar.config.WorldSpec;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** Creates the initial scientist-visible state without hidden oracle details. */
final class PublicStateWriter {
    private PublicStateWriter() {}

    static void write(
            Path stateDirectory,
            WorldSpec world,
            List<InitialMeasurement> measurements
    ) throws IOException {
        Files.createDirectories(stateDirectory);
        Files.createDirectories(stateDirectory.resolve("prism"));
        writeProject(stateDirectory.resolve("project.json"), world);
        writeCompounds(stateDirectory.resolve("compounds.tsv"), world);
        writeMeasurements(stateDirectory.resolve("measurements.tsv"), measurements);
        writeSyntheses(stateDirectory.resolve("syntheses.tsv"), world);
        writeEvents(stateDirectory.resolve("events.jsonl"), world, measurements);
    }

    private static void writeProject(Path path, WorldSpec world) throws IOException {
        Map<String, Object> project = new LinkedHashMap<>();
        project.put("synthesisar_version", world.synthesisarVersion());
        project.put("name", world.project().name());
        project.put("current_date", world.project().startDate().toString());
        project.put("status", "active");
        project.put("brief", "Three HTS hits have been identified. Design compounds to satisfy the candidate profile.");
        project.put("starting_compound_ids", world.startingCompounds().stream()
                .map(WorldSpec.StartingCompound::id).toList());
        List<Map<String, Object>> assays = new ArrayList<>();
        for (var entry : world.assays().entrySet()) {
            Map<String, Object> assay = new LinkedHashMap<>();
            assay.put("id", entry.getKey());
            assay.put("endpoint", entry.getValue().oracle());
            assay.put("turnaround_days", entry.getValue().turnaroundDays());
            assay.put("capacity_per_day", entry.getValue().capacityPerDay());
            assays.add(assay);
        }
        project.put("available_assays", assays);
        JsonNode goal = world.projectGoal();
        project.put("project_goal", goal);
        GeneratedFiles.writeJson(path, project);
    }

    private static void writeCompounds(Path path, WorldSpec world) throws IOException {
        GeneratedFiles.atomicWrite(path, output -> {
            try (BufferedWriter writer = new BufferedWriter(
                    new OutputStreamWriter(output, StandardCharsets.UTF_8))) {
                writer.write("compound_id\tsmiles\tstatus\tparent_id\tdesign_rationale\tseries"
                        + "\tregistered_date\tsynthesis_completed_date\tsource");
                writer.newLine();
                for (WorldSpec.StartingCompound compound : world.startingCompounds()) {
                    writer.write(String.join("\t",
                            compound.id(),
                            compound.smiles(),
                            "synthesized",
                            "",
                            "HTS hit",
                            "",
                            world.project().startDate().toString(),
                            world.project().startDate().toString(),
                            "HTS"));
                    writer.newLine();
                }
            }
        });
    }

    private static void writeMeasurements(
            Path path,
            List<InitialMeasurement> measurements
    ) throws IOException {
        GeneratedFiles.atomicWrite(path, output -> {
            try (BufferedWriter writer = new BufferedWriter(
                    new OutputStreamWriter(output, StandardCharsets.UTF_8))) {
                writer.write("measurement_id\tcompound_id\tassay_id\tendpoint\tvalue\tunit\tmeasured_date");
                writer.newLine();
                for (InitialMeasurement measurement : measurements) {
                    writer.write(String.join("\t",
                            measurement.measurementId(),
                            measurement.compoundId(),
                            measurement.assayId(),
                            measurement.endpoint(),
                            String.format(Locale.ROOT, "%.4f", measurement.observedValue()),
                            measurement.unit(),
                            measurement.measuredDate()));
                    writer.newLine();
                }
            }
        });
    }

    private static void writeSyntheses(Path path, WorldSpec world) throws IOException {
        GeneratedFiles.atomicWrite(path, output -> {
            try (BufferedWriter writer = new BufferedWriter(
                    new OutputStreamWriter(output, StandardCharsets.UTF_8))) {
                writer.write("synthesis_id\tcompound_id\tstatus\trequested_date\tcompleted_date\tsource");
                writer.newLine();
                for (WorldSpec.StartingCompound compound : world.startingCompounds()) {
                    writer.write(String.join("\t",
                            "HIST-" + compound.id(),
                            compound.id(),
                            "complete",
                            world.project().startDate().toString(),
                            world.project().startDate().toString(),
                            "pre_project_hts_inventory"));
                    writer.newLine();
                }
            }
        });
    }

    private static void writeEvents(
            Path path,
            WorldSpec world,
            List<InitialMeasurement> measurements
    ) throws IOException {
        GeneratedFiles.atomicWrite(path, output -> {
            try (BufferedWriter writer = new BufferedWriter(
                    new OutputStreamWriter(output, StandardCharsets.UTF_8))) {
                Map<String, Object> started = new LinkedHashMap<>();
                started.put("event_id", "EVT-000001");
                started.put("date", world.project().startDate().toString());
                started.put("type", "project_started");
                started.put("project", world.project().name());
                started.put("starting_compound_ids", world.startingCompounds().stream()
                        .map(WorldSpec.StartingCompound::id).toList());
                writer.write(GeneratedFiles.jsonMapper().writeValueAsString(started));
                writer.newLine();

                int eventIndex = 2;
                for (InitialMeasurement measurement : measurements) {
                    Map<String, Object> event = new LinkedHashMap<>();
                    event.put("event_id", String.format(Locale.ROOT, "EVT-%06d", eventIndex++));
                    event.put("date", measurement.measuredDate());
                    event.put("type", "measurement_released");
                    event.put("measurement_id", measurement.measurementId());
                    event.put("compound_id", measurement.compoundId());
                    event.put("assay_id", measurement.assayId());
                    writer.write(GeneratedFiles.jsonMapper().writeValueAsString(event));
                    writer.newLine();
                }
            }
        });
    }

    record InitialMeasurement(
            String measurementId,
            String compoundId,
            String assayId,
            String endpoint,
            double observedValue,
            String unit,
            String measuredDate
    ) {}
}
