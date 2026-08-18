package tech.molecules.synthesisar.oracle;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.util.LinkedHashMap;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

class FormulaOraclePlanTest {
    @Test
    void ordersAndEvaluatesEndpointDependencies() {
        Map<String, WorldSpec.Endpoint> endpoints = new LinkedHashMap<>();
        endpoints.put("solubility", endpoint("4.2 - 0.65 * logd - 0.003 * mw"));
        endpoints.put("logd", endpoint("-0.3 + 0.9 * clogp - 0.004 * tpsa"));

        FormulaOraclePlan plan = FormulaOraclePlan.compile(endpoints, DescriptorRegistry.names());
        Map<String, Double> values = plan.evaluate(OclChemistry.parseSmiles("CCOc1ccccc1"));

        assertEquals(java.util.List.of("logd", "solubility"), plan.evaluationOrder());
        assertTrue(Double.isFinite(values.get("logd")));
        assertTrue(Double.isFinite(values.get("solubility")));
    }

    @Test
    void rejectsUnknownVariablesAndCycles() {
        assertThrows(IllegalArgumentException.class,
                () -> FormulaOraclePlan.compile(Map.of("a", endpoint("made_up + 1")), DescriptorRegistry.names()));
        Map<String, WorldSpec.Endpoint> cycle = Map.of("a", endpoint("b + 1"), "b", endpoint("a + 1"));
        assertThrows(IllegalArgumentException.class, () -> FormulaOraclePlan.compile(cycle, DescriptorRegistry.names()));
    }

    private static WorldSpec.Endpoint endpoint(String expression) {
        return new WorldSpec.Endpoint(new WorldSpec.Oracle("formula", expression), null);
    }
}
