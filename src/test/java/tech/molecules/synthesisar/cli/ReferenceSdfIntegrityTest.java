package tech.molecules.synthesisar.cli;

import com.actelion.research.chem.io.SDFileParser;
import org.junit.jupiter.api.Test;

import java.nio.file.Path;
import java.util.HashSet;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

class ReferenceSdfIntegrityTest {
    @Test
    void generatedReferenceFilesRoundTripThroughOpenChemLib() {
        verify("target_refs.sdf", 6, 6, 6);
        verify("target_conformers.sdf", 70, 6, 6);
    }

    private static void verify(String fileName, int expectedRecords, int expectedReferences, int expectedPrimary) {
        Path path = Path.of("examples", "aurora", "hidden", fileName);
        String[] fields = {"SYNTHESISAR_REFERENCE_ID", "PRIMARY_REFERENCE", "MMFF94SPLUS_ENERGY"};
        SDFileParser parser = new SDFileParser(path.toFile(), fields);
        int records = 0;
        int primary = 0;
        Set<String> references = new HashSet<>();
        while (parser.next()) {
            records++;
            assertTrue(parser.getMolecule().is3D(), fileName + " contains a non-3D molecule");
            references.add(parser.getFieldData(0));
            if (Boolean.parseBoolean(parser.getFieldData(1))) primary++;
            assertTrue(Double.isFinite(Double.parseDouble(parser.getFieldData(2))));
        }
        assertEquals(expectedRecords, records, fileName);
        assertEquals(expectedReferences, references.size(), fileName);
        assertEquals(expectedPrimary, primary, fileName);
    }
}
