package tech.molecules.synthesisar.config;

import com.fasterxml.jackson.annotation.JsonProperty;
import com.fasterxml.jackson.databind.JsonNode;

import java.time.LocalDate;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Human-authored, pre-resolution world definition. */
public record WorldSpec(
        @JsonProperty("synthesisar_version") String synthesisarVersion,
        Project project,
        @JsonProperty("starting_compounds") List<StartingCompound> startingCompounds,
        @JsonProperty("chemical_space") JsonNode chemicalSpace,
        @JsonProperty("potency_oracle") JsonNode potencyOracle,
        List<JsonNode> offtargets,
        Map<String, Endpoint> endpoints,
        Map<String, Assay> assays,
        Synthesis synthesis,
        @JsonProperty("project_goal") JsonNode projectGoal
) {
    public WorldSpec {
        startingCompounds = startingCompounds == null ? List.of() : List.copyOf(startingCompounds);
        offtargets = offtargets == null ? List.of() : List.copyOf(offtargets);
        endpoints = endpoints == null ? Map.of() : Collections.unmodifiableMap(new LinkedHashMap<>(endpoints));
        assays = assays == null ? Map.of() : Collections.unmodifiableMap(new LinkedHashMap<>(assays));
    }

    public record Project(String name, long seed, @JsonProperty("start_date") LocalDate startDate) {}

    public record StartingCompound(String id, String smiles) {}

    public record Endpoint(Oracle oracle, @JsonProperty("hidden_field") HiddenField hiddenField) {}

    public record Oracle(String type, String expression) {}

    public record HiddenField(
            double amplitude,
            int neighbors,
            @JsonProperty("kernel_width") double kernelWidth,
            @JsonProperty("calibration_mean") Double calibrationMean,
            @JsonProperty("calibration_sd") Double calibrationSd
    ) {}

    public record Assay(
            String oracle,
            @JsonProperty("turnaround_days") int turnaroundDays,
            @JsonProperty("capacity_per_day") int capacityPerDay,
            @JsonProperty("noise_sd") double noiseSd
    ) {}

    public record Synthesis(
            @JsonProperty("turnaround_days") Turnaround turnaroundDays,
            @JsonProperty("capacity_per_day") int capacityPerDay,
            @JsonProperty("success_probability") double successProbability
    ) {}

    public record Turnaround(double mean, double sd) {}
}
