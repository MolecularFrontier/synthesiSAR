package tech.molecules.synthesisar.world;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;

public record AnchorRecord(
        String anchorId,
        String chemblId,
        String smiles,
        String idcode,
        long[] fingerprint,
        int nearestStartingIndex,
        double maxStartingSimilarity,
        String scaffoldId,
        Map<String, Double> randomValues
) {
    public AnchorRecord {
        if (anchorId == null || anchorId.isBlank()) throw new IllegalArgumentException("anchorId is required");
        if (chemblId == null || chemblId.isBlank()) throw new IllegalArgumentException("chemblId is required");
        if (smiles == null || smiles.isBlank()) throw new IllegalArgumentException("smiles is required");
        if (idcode == null || idcode.isBlank()) throw new IllegalArgumentException("idcode is required");
        if (fingerprint == null || fingerprint.length == 0) throw new IllegalArgumentException("fingerprint is required");
        fingerprint = fingerprint.clone();
        randomValues = randomValues == null
                ? Map.of()
                : Collections.unmodifiableMap(new LinkedHashMap<>(randomValues));
    }

    @Override
    public long[] fingerprint() {
        return fingerprint.clone();
    }

    long[] fingerprintView() {
        return fingerprint;
    }

    public AnchorRecord withRandomValues(Map<String, Double> values) {
        return new AnchorRecord(
                anchorId, chemblId, smiles, idcode, fingerprint,
                nearestStartingIndex, maxStartingSimilarity, scaffoldId, values);
    }
}
