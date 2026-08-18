package tech.molecules.synthesisar.config;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.oracle.DescriptorRegistry;
import tech.molecules.synthesisar.oracle.FormulaOraclePlan;

import java.nio.file.Path;

import static org.junit.jupiter.api.Assertions.assertEquals;

class WorldLoaderTest {
    @Test
    void loadsAndValidatesAuroraExample() throws Exception {
        WorldSpec world = new WorldLoader().load(Path.of("examples/aurora/world.yaml"));

        assertEquals("Project Aurora", world.project().name());
        assertEquals(3, world.startingCompounds().size());
        assertEquals(java.util.List.of("logd", "solubility", "hlm", "permeability"),
                FormulaOraclePlan.compile(world.endpoints(), DescriptorRegistry.names()).evaluationOrder());
    }
}
