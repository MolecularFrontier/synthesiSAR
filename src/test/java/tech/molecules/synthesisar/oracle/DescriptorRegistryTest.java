package tech.molecules.synthesisar.oracle;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.chem.OclChemistry;

import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

class DescriptorRegistryTest {
    @Test
    void calculatesTheFixedDescriptorVocabulary() {
        Map<String, Double> descriptors = DescriptorRegistry.calculate(OclChemistry.parseSmiles("CCOc1ccccc1"));

        assertEquals(DescriptorRegistry.names(), descriptors.keySet());
        assertEquals(9.0, descriptors.get("heavy_atoms"));
        assertEquals(1.0, descriptors.get("aromatic_rings"));
        assertTrue(descriptors.get("mw") > 120 && descriptors.get("mw") < 125);
        assertTrue(descriptors.get("fraction_csp3") > 0);
    }
}
