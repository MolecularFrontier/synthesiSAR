package tech.molecules.synthesisar.config;

import com.fasterxml.jackson.databind.DeserializationFeature;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.PropertyNamingStrategies;
import com.fasterxml.jackson.databind.json.JsonMapper;
import com.fasterxml.jackson.dataformat.yaml.YAMLFactory;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.formula.Expression;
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
        if (world == null) throw new WorldValidationException(List.of("document is empty"));
        if (!"0.1".equals(world.synthesisarVersion())) {
            problems.add("synthesisar_version must be '0.1'");
        }
        if (world.project() == null) {
            problems.add("project is required");
        } else {
            requireText(world.project().name(), "project.name", problems);
            if (world.project().startDate() == null) problems.add("project.start_date is required");
        }
        validateStartingCompounds(world, problems);
        validateChemicalSpace(world.chemicalSpace(), problems);
        validatePotencyOracle(world.potencyOracle(), problems);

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
            validateHiddenField("endpoints." + id + ".hidden_field", endpoint.hiddenField(), problems);
        }
        for (var entry : world.assays().entrySet()) {
            WorldSpec.Assay assay = entry.getValue();
            if (assay == null) {
                problems.add("assays." + entry.getKey() + " is required");
                continue;
            }
            requireText(assay.oracle(), "assays." + entry.getKey() + ".oracle", problems);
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

    private static void validateStartingCompounds(WorldSpec world, List<String> problems) {
        if (world.startingCompounds().isEmpty()) {
            problems.add("at least one starting_compound is required");
        }
        Set<String> ids = new HashSet<>();
        for (int i = 0; i < world.startingCompounds().size(); i++) {
            WorldSpec.StartingCompound compound = world.startingCompounds().get(i);
            String prefix = "starting_compounds[" + i + "]";
            if (compound == null) {
                problems.add(prefix + " is required");
                continue;
            }
            requireText(compound.id(), prefix + ".id", problems);
            requireText(compound.smiles(), prefix + ".smiles", problems);
            if (compound.id() != null && !ids.add(compound.id())) problems.add("duplicate compound id: " + compound.id());
            if (compound.smiles() != null && !compound.smiles().isBlank()) {
                try {
                    OclChemistry.parseSmiles(compound.smiles());
                } catch (IllegalArgumentException e) {
                    problems.add(prefix + ".smiles: " + e.getMessage());
                }
            }
        }
    }

    private static void validateChemicalSpace(WorldSpec.ChemicalSpace space, List<String> problems) {
        if (space == null) {
            problems.add("chemical_space is required");
            return;
        }
        requireText(space.source(), "chemical_space.source", problems);
        WorldSpec.Anchors anchors = space.anchors();
        if (anchors == null) {
            problems.add("chemical_space.anchors is required");
            return;
        }
        if (anchors.count() <= 0) problems.add("chemical_space.anchors.count must be > 0");
        if (anchors.candidateCountPerStart() <= 0) {
            problems.add("chemical_space.anchors.candidate_count_per_start must be > 0");
        }
        if (!"nearest_to_any_starting_compound".equals(anchors.strategy())) {
            problems.add("chemical_space.anchors.strategy must be 'nearest_to_any_starting_compound'");
        }
        if (!"ocl_ffp".equals(anchors.fingerprint())) {
            problems.add("chemical_space.anchors.fingerprint must be 'ocl_ffp'");
        }
    }

    private static void validatePotencyOracle(WorldSpec.PotencyOracle oracle, List<String> problems) {
        if (oracle == null) {
            problems.add("potency_oracle is required");
            return;
        }
        if (!"phesa_consensus".equals(oracle.type())) {
            problems.add("potency_oracle.type must be 'phesa_consensus'");
        }
        if (oracle.references() == null) {
            problems.add("potency_oracle.references is required");
        } else {
            if (!"sdf".equals(oracle.references().source())) {
                problems.add("potency_oracle.references.source must be 'sdf'");
            }
            requireText(oracle.references().file(), "potency_oracle.references.file", problems);
            requireText(oracle.references().ensembleFile(), "potency_oracle.references.ensemble_file", problems);
        }
        if (oracle.consensus() == null) {
            problems.add("potency_oracle.consensus is required");
        } else {
            validateConsensus(oracle.consensus(), problems);
        }
        if (oracle.transform() == null) {
            problems.add("potency_oracle.transform is required");
        } else if ("ranked_bridge".equals(oracle.consensus() == null ? null : oracle.consensus().type())) {
            if (oracle.transform().intercept() == null || !Double.isFinite(oracle.transform().intercept())) {
                problems.add("potency_oracle.transform.intercept must be a finite number for ranked_bridge");
            }
            if (oracle.transform().expression() != null) {
                problems.add("potency_oracle.transform.expression is not supported for ranked_bridge");
            }
        } else {
            requireText(oracle.transform().expression(), "potency_oracle.transform.expression", problems);
            if (oracle.transform().expression() != null) {
                try {
                    Expression transform = Expression.compile(oracle.transform().expression());
                    for (String variable : transform.variables()) {
                        if (!"score".equals(variable)) {
                            problems.add("potency_oracle.transform uses unknown variable '" + variable + "'");
                        }
                    }
                } catch (IllegalArgumentException e) {
                    problems.add("potency_oracle.transform: " + e.getMessage());
                }
            }
        }
        validateHiddenField("potency_oracle.hidden_field", oracle.hiddenField(), problems);
    }

    private static void validateConsensus(WorldSpec.Consensus consensus, List<String> problems) {
        String type = consensus.type() == null ? "weighted" : consensus.type();
        if ("weighted".equals(type)) {
            if (consensus.meanWeight() == null
                    || consensus.geometricWeight() == null
                    || consensus.bestMatchWeight() == null
                    || consensus.epsilon() == null) {
                problems.add("weighted potency_oracle.consensus requires mean_weight, geometric_weight, best_match_weight, and epsilon");
                return;
            }
            double total = consensus.meanWeight() + consensus.geometricWeight() + consensus.bestMatchWeight();
            if (consensus.meanWeight() < 0
                    || consensus.geometricWeight() < 0
                    || consensus.bestMatchWeight() < 0) {
                problems.add("potency_oracle consensus weights must be >= 0");
            }
            if (!(total > 0)) problems.add("potency_oracle consensus weights must have a positive sum");
            if (!(consensus.epsilon() > 0)) problems.add("potency_oracle.consensus.epsilon must be > 0");
            return;
        }
        if (!"ranked_bridge".equals(type)) {
            problems.add("potency_oracle.consensus.type must be 'weighted' or 'ranked_bridge'");
            return;
        }
        if (consensus.similarityCap() == null
                || !(consensus.similarityCap() > 0.0 && consensus.similarityCap() <= 1.0)) {
            problems.add("potency_oracle.consensus.similarity_cap must be > 0 and <= 1");
        }
        if (consensus.linear().isEmpty()) {
            problems.add("potency_oracle.consensus.linear must contain at least one rank weight");
        }
        Set<Integer> usedRanks = new HashSet<>();
        for (int i = 0; i < consensus.linear().size(); i++) {
            WorldSpec.RankWeight term = consensus.linear().get(i);
            String prefix = "potency_oracle.consensus.linear[" + i + "]";
            if (term == null) {
                problems.add(prefix + " is required");
                continue;
            }
            if (term.rank() <= 0) problems.add(prefix + ".rank must be > 0");
            if (!usedRanks.add(term.rank())) problems.add(prefix + ".rank is duplicated");
            if (!Double.isFinite(term.weight()) || term.weight() < 0) {
                problems.add(prefix + ".weight must be finite and >= 0");
            }
        }
        WorldSpec.Bridge bridge = consensus.bridge();
        if (bridge == null) {
            problems.add("potency_oracle.consensus.bridge is required");
            return;
        }
        if (bridge.ranks().isEmpty()) problems.add("potency_oracle.consensus.bridge.ranks must not be empty");
        for (int i = 0; i < bridge.ranks().size(); i++) {
            Integer rankValue = bridge.ranks().get(i);
            if (rankValue == null) {
                problems.add("potency_oracle.consensus.bridge.ranks[" + i + "] is required");
                continue;
            }
            int rank = rankValue;
            if (rank <= 0) problems.add("potency_oracle.consensus.bridge.ranks[" + i + "] must be > 0");
            if (!usedRanks.add(rank)) problems.add("potency_oracle.consensus rank " + rank + " is duplicated");
        }
        if (!Double.isFinite(bridge.threshold()) || bridge.threshold() < 0
                || (consensus.similarityCap() != null && bridge.threshold() >= consensus.similarityCap())) {
            problems.add("potency_oracle.consensus.bridge.threshold must be >= 0 and below similarity_cap");
        }
        if (!Double.isFinite(bridge.exponent()) || !(bridge.exponent() > 0)) {
            problems.add("potency_oracle.consensus.bridge.exponent must be finite and > 0");
        }
        if (!Double.isFinite(bridge.weight()) || bridge.weight() < 0) {
            problems.add("potency_oracle.consensus.bridge.weight must be finite and >= 0");
        }
        if (!Double.isFinite(bridge.maxContribution()) || bridge.maxContribution() < 0) {
            problems.add("potency_oracle.consensus.bridge.max_contribution must be finite and >= 0");
        }
    }

    private static void validateHiddenField(
            String prefix,
            WorldSpec.HiddenField field,
            List<String> problems
    ) {
        if (field == null) return;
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
