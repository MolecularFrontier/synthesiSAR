package tech.molecules.synthesisar.world;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

class HiddenFieldCalibratorTest {
    @Test
    void calibrationIsFiniteAndReproducible() {
        List<String> smiles = List.of(
                "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "c1ccncc1", "C1CCCCC1");
        List<AnchorRecord> anchors = new ArrayList<>();
        for (int i = 0; i < smiles.size(); i++) {
            var molecule = OclChemistry.parseSmiles(smiles.get(i));
            anchors.add(new AnchorRecord(
                    "A" + i,
                    "C" + i,
                    smiles.get(i),
                    OclChemistry.idcode(molecule),
                    OclChemistry.fingerprint(molecule),
                    0,
                    1.0,
                    "S" + i,
                    Map.of("potency", (double) i - 2.0)));
        }
        Map<String, WorldSpec.HiddenField> fields = new LinkedHashMap<>();
        fields.put("potency", new WorldSpec.HiddenField(0.5, 3, 0.1, null, null));

        var first = HiddenFieldCalibrator.calibrate(anchors, fields, 5).get("potency");
        var second = HiddenFieldCalibrator.calibrate(anchors, fields, 5).get("potency");

        assertEquals(5, first.samples());
        assertEquals(first.mean(), second.mean());
        assertEquals(first.standardDeviation(), second.standardDeviation());
        assertTrue(Double.isFinite(first.mean()));
        assertTrue(first.standardDeviation() > 0);
    }
}
