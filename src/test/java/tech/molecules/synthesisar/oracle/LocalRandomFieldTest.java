package tech.molecules.synthesisar.oracle;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.chem.OclChemistry;

import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;

class LocalRandomFieldTest {
    @Test
    void returnsTheNearestAnchorWhenUsingOneNeighbor() {
        long[] benzene = ffp("c1ccccc1");
        long[] cyclohexane = ffp("C1CCCCC1");
        LocalRandomField field = new LocalRandomField(List.of(
                new LocalRandomField.Anchor("aromatic", benzene, 1.25),
                new LocalRandomField.Anchor("aliphatic", cyclohexane, -0.75)
        ), 1, 0.1, 0, 1, 0.4);

        assertEquals(1.25, field.raw(benzene), 1e-12);
        assertEquals(-0.3, field.contribution(cyclohexane), 1e-12);
    }

    @Test
    void keyedNoiseIsStableAndEndpointSpecific() {
        double first = DeterministicNoise.gaussian(712938, "hlm", "CHEMBL1");
        assertEquals(first, DeterministicNoise.gaussian(712938, "hlm", "CHEMBL1"));
        assertNotEquals(first, DeterministicNoise.gaussian(712938, "potency", "CHEMBL1"));
    }

    private static long[] ffp(String smiles) {
        return OclChemistry.fingerprint(OclChemistry.parseSmiles(smiles));
    }
}
