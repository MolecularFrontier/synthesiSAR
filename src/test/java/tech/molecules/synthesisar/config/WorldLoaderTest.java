package tech.molecules.synthesisar.config;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.oracle.DescriptorRegistry;
import tech.molecules.synthesisar.oracle.FormulaOraclePlan;

import java.nio.file.Path;
import java.nio.file.Files;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

class WorldLoaderTest {
    @Test
    void loadsAndValidatesAuroraExample() throws Exception {
        WorldSpec world = new WorldLoader().load(Path.of("examples/aurora/world.yaml"));

        assertEquals("Project Aurora", world.project().name());
        assertEquals(3, world.startingCompounds().size());
        assertEquals(20_000, world.chemicalSpace().anchors().count());
        assertEquals("ranked_bridge", world.potencyOracle().consensus().type());
        assertEquals(0.75, world.potencyOracle().consensus().similarityCap());
        assertEquals(java.util.List.of(3, 4, 5), world.potencyOracle().consensus().bridge().ranks());
        assertEquals(4.0, world.potencyOracle().transform().intercept());
        assertEquals(0, world.offtargets().size());
        assertEquals(java.util.List.of("logd", "solubility", "hlm", "permeability"),
                FormulaOraclePlan.compile(world.endpoints(), DescriptorRegistry.names()).evaluationOrder());
    }

    @Test
    void rejectsBridgeThresholdAtOrAboveSimilarityCap(
            @org.junit.jupiter.api.io.TempDir Path temporaryDirectory
    ) throws Exception {
        String yaml = Files.readString(Path.of("examples/aurora/world.yaml"))
                .replace("threshold: 0.40", "threshold: 0.80");
        Path invalidWorld = temporaryDirectory.resolve("world.yaml");
        Files.writeString(invalidWorld, yaml);

        WorldValidationException error = assertThrows(
                WorldValidationException.class, () -> new WorldLoader().load(invalidWorld));
        assertTrue(error.getMessage().contains(
                "potency_oracle.consensus.bridge.threshold must be >= 0 and below similarity_cap"));
    }
}
