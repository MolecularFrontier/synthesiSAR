package tech.molecules.synthesisar.world;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import tech.molecules.synthesisar.chem.OclChemistry;

import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;

class AnchorStoreTest {
    @TempDir
    Path temporaryDirectory;

    @Test
    void roundTripsFingerprintsAndFrozenValues() throws Exception {
        var molecule = OclChemistry.parseSmiles("Cc1ccccc1");
        AnchorRecord anchor = new AnchorRecord(
                "ANCHOR_00001",
                "CHEMBL1",
                "Cc1ccccc1",
                OclChemistry.idcode(molecule),
                OclChemistry.fingerprint(molecule),
                0,
                0.75,
                "scaffold",
                Map.of("potency", -0.25, "logd", 1.5));
        Path path = temporaryDirectory.resolve("anchors.tsv.gz");

        AnchorStore.write(path, List.of(anchor), List.of("potency", "logd"));
        AnchorStore.LoadedAnchors loaded = AnchorStore.read(path);

        assertEquals(List.of("potency", "logd"), loaded.fieldIds());
        assertEquals(1, loaded.anchors().size());
        AnchorRecord roundTripped = loaded.anchors().getFirst();
        assertEquals(anchor.anchorId(), roundTripped.anchorId());
        assertArrayEquals(anchor.fingerprint(), roundTripped.fingerprint());
        assertEquals(anchor.randomValues(), roundTripped.randomValues());
    }
}
