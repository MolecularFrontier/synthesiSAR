package tech.molecules.synthesisar.config;

import com.fasterxml.jackson.annotation.JsonProperty;
import com.fasterxml.jackson.annotation.JsonInclude;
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
        @JsonProperty("chemical_space") ChemicalSpace chemicalSpace,
        @JsonProperty("potency_oracle") PotencyOracle potencyOracle,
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

    public record ChemicalSpace(String source, Anchors anchors) {}

    public record Anchors(
            int count,
            String strategy,
            @JsonProperty("candidate_count_per_start") int candidateCountPerStart,
            String fingerprint,
            @JsonProperty("diversity_selection") DiversitySelection diversitySelection
    ) {}

    public record DiversitySelection(boolean enabled) {}

    public record PotencyOracle(
            String type,
            References references,
            Consensus consensus,
            Transform transform,
            @JsonProperty("hidden_field") HiddenField hiddenField
    ) {}

    public record References(
            String source,
            String file,
            @JsonProperty("ensemble_file") String ensembleFile,
            ConformerSettings conformers
    ) {}

    public record ConformerSettings(boolean generate, String selection) {}

    @JsonInclude(JsonInclude.Include.NON_EMPTY)
    public record Consensus(
            String type,
            @JsonProperty("mean_weight") Double meanWeight,
            @JsonProperty("geometric_weight") Double geometricWeight,
            @JsonProperty("best_match_weight") Double bestMatchWeight,
            Double epsilon,
            @JsonProperty("similarity_cap") Double similarityCap,
            List<RankWeight> linear,
            Bridge bridge
    ) {
        public Consensus(double meanWeight, double geometricWeight, double bestMatchWeight, double epsilon) {
            this("weighted", meanWeight, geometricWeight, bestMatchWeight, epsilon, null, null, null);
        }

        public Consensus {
            linear = linear == null ? List.of() : List.copyOf(linear);
        }
    }

    public record RankWeight(int rank, double weight) {}

    public record Bridge(
            List<Integer> ranks,
            double threshold,
            double exponent,
            double weight,
            @JsonProperty("max_contribution") double maxContribution
    ) {
        public Bridge {
            ranks = ranks == null ? List.of() : List.copyOf(ranks);
        }
    }

    @JsonInclude(JsonInclude.Include.NON_NULL)
    public record Transform(String expression, Double intercept) {
        public Transform(String expression) {
            this(expression, null);
        }
    }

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
