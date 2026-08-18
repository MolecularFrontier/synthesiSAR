package tech.molecules.synthesisar.config;

import com.fasterxml.jackson.databind.DeserializationFeature;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.PropertyNamingStrategies;
import com.fasterxml.jackson.databind.json.JsonMapper;
import com.fasterxml.jackson.dataformat.yaml.YAMLFactory;
import tech.molecules.synthesisar.oracle.DescriptorRegistry;
import tech.molecules.synthesisar.oracle.FormulaOraclePlan;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

public final class WorldLoader {
    private final ObjectMapper mapper;

    public WorldLoader() {
        mapper = JsonMapper.builder(new YAMLFactory())
                .propertyNamingStrategy(PropertyNamingStrategies.SNAKE_CASE)
                .enable(DeserializationFeature.FAIL_ON_UNKNOWN_PROPERTIES)
                .build()
                .findAndRegisterModules();
    }

    public WorldSpec load(Path path) throws IOException {
        WorldSpec world = mapper.readValue(path.toFile(), WorldSpec.class);
        validate(world);
        return world;
    }

    public void validate(WorldSpec world) {
        List<String> problems = new ArrayList<>();
        if (world == null) {
            throw new WorldValidationException(List.of("document is empty"));
        }
        if (!"0.1".equals(world.synthesisarVersion())) {
            problems.add("synthesisar_version must be '0.1'");
        }
        if (world.project() == null) {
            problems.add("project is required");
        } else {
            requireText(world.project().name(), "project.name", problems);
            if (world.project().startDate() == null) problems.add("project.start_date is required");
        }
        if (world.startingCompounds().isEmpty()) {
            problems.add("at least one starting_compound is required");
        }
        Set<String> ids = new HashSet<>();
        for (int i = 0; i < world.startingCompounds().size(); i++) {
            WorldSpec.StartingCompound compound = world.startingCompounds().get(i);
            String prefix = "starting_compounds[" + i + "]";
            requireText(compound.id(), prefix + ".id", problems);
            requireText(compound.smiles(), prefix + ".smiles", problems);
            if (compound.id() != null && !ids.add(compound.id())) problems.add("duplicate compound id: " + compound.id());
        }
        for (var entry : world.endpoints().entrySet()) {
            String id = entry.getKey();
            WorldSpec.Endpoint endpoint = entry.getValue();
            if (endpoint == null || endpoint.oracle() == null) {
                problems.add("endpoints." + id + ".oracle is required");
                continue;
            }
            if ("formula".equals(endpoint.oracle().type())) {
                requireText(endpoint.oracle().expression(), "endpoints." + id + ".oracle.expression", problems);
            }
            validateHiddenField(id, endpoint.hiddenField(), problems);
        }
        for (var entry : world.assays().entrySet()) {
            WorldSpec.Assay assay = entry.getValue();
            if (assay.turnaroundDays() < 0) problems.add("assays." + entry.getKey() + ".turnaround_days must be >= 0");
            if (assay.capacityPerDay() <= 0) problems.add("assays." + entry.getKey() + ".capacity_per_day must be > 0");
            if (assay.noiseSd() < 0) problems.add("assays." + entry.getKey() + ".noise_sd must be >= 0");
        }
        if (world.synthesis() != null) {
            if (world.synthesis().turnaroundDays() == null) problems.add("synthesis.turnaround_days is required");
            else {
                if (world.synthesis().turnaroundDays().mean() < 0) problems.add("synthesis.turnaround_days.mean must be >= 0");
                if (world.synthesis().turnaroundDays().sd() < 0) problems.add("synthesis.turnaround_days.sd must be >= 0");
            }
            if (world.synthesis().capacityPerDay() <= 0) problems.add("synthesis.capacity_per_day must be > 0");
            if (world.synthesis().successProbability() < 0 || world.synthesis().successProbability() > 1) {
                problems.add("synthesis.success_probability must be between 0 and 1");
            }
        }
        try {
            FormulaOraclePlan.compile(world.endpoints(), DescriptorRegistry.names());
        } catch (IllegalArgumentException e) {
            problems.add(e.getMessage());
        }
        if (!problems.isEmpty()) throw new WorldValidationException(problems);
    }

    private static void validateHiddenField(String id, WorldSpec.HiddenField field, List<String> problems) {
        if (field == null) return;
        String prefix = "endpoints." + id + ".hidden_field";
        if (field.amplitude() < 0) problems.add(prefix + ".amplitude must be >= 0");
        if (field.neighbors() <= 0) problems.add(prefix + ".neighbors must be > 0");
        if (!(field.kernelWidth() > 0)) problems.add(prefix + ".kernel_width must be > 0");
        if (field.calibrationSd() != null && !(field.calibrationSd() > 0)) {
            problems.add(prefix + ".calibration_sd must be > 0");
        }
    }

    private static void requireText(String value, String path, List<String> problems) {
        if (value == null || value.isBlank()) problems.add(path + " is required");
    }
}
