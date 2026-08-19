package tech.molecules.synthesisar.world;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.io.BufferedWriter;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

class AnchorSelectorTest {
    @TempDir
    Path temporaryDirectory;

    @Test
    void selectsDeterministicBalancedNeighborhoods() throws Exception {
        Path source = temporaryDirectory.resolve("pool.tsv.gz");
        writePool(source, List.of(
                row("CHEMBL1", "c1ccccc1"),
                row("CHEMBL2", "Cc1ccccc1"),
                row("CHEMBL3", "CCc1ccccc1"),
                row("CHEMBL4", "c1ccncc1"),
                row("CHEMBL5", "Cc1ccncc1"),
                row("CHEMBL6", "CCc1ccncc1"),
                row("CHEMBL7", "C1CCCCC1"),
                row("CHEMBL8", "CC1CCCCC1")));

        List<WorldSpec.StartingCompound> starts = List.of(
                new WorldSpec.StartingCompound("A", "c1ccccc1"),
                new WorldSpec.StartingCompound("B", "c1ccncc1"));
        AnchorSelector selector = new AnchorSelector(4, 4, true);
        AnchorSelector.SelectionResult first = selector.select(source, starts, null);
        AnchorSelector.SelectionResult second = selector.select(source, starts, null);

        assertEquals(4, first.anchors().size());
        assertEquals(
                first.anchors().stream().map(AnchorRecord::chemblId).toList(),
                second.anchors().stream().map(AnchorRecord::chemblId).toList());
        assertEquals(4, first.anchorsPerStartingCompound()[0] + first.anchorsPerStartingCompound()[1]);
        assertTrue(first.anchorsPerStartingCompound()[0] > 0);
        assertTrue(first.anchorsPerStartingCompound()[1] > 0);
    }

    private static String row(String id, String smiles) {
        String idcode = OclChemistry.idcode(OclChemistry.parseSmiles(smiles));
        return String.join("\t", id, smiles, idcode, "1", "");
    }

    private static void writePool(Path path, List<String> rows) throws Exception {
        try (GZIPOutputStream gzip = new GZIPOutputStream(Files.newOutputStream(path));
             BufferedWriter writer = new BufferedWriter(
                     new OutputStreamWriter(gzip, StandardCharsets.UTF_8))) {
            writer.write("chembl_id\tchembl_smiles\tidcode\tnum_fragments\tquality_flags");
            writer.newLine();
            for (String row : rows) {
                writer.write(row);
                writer.newLine();
            }
        }
    }
}
