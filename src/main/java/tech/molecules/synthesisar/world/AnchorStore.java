package tech.molecules.synthesisar.world;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/** Portable deterministic v0.1 anchor storage. */
public final class AnchorStore {
    private AnchorStore() {}

    public static void write(
            Path destination,
            List<AnchorRecord> anchors,
            List<String> fieldIds
    ) throws IOException {
        List<String> orderedFields = List.copyOf(fieldIds);
        GeneratedFiles.atomicWrite(destination, output -> {
            try (GZIPOutputStream gzip = new GZIPOutputStream(output, 1 << 20);
                 BufferedWriter writer = new BufferedWriter(
                         new OutputStreamWriter(gzip, StandardCharsets.UTF_8), 1 << 20)) {
                List<String> header = new ArrayList<>(List.of(
                        "anchor_id", "chembl_id", "smiles", "idcode", "ffp512_hex",
                        "nearest_starting_index", "max_starting_similarity", "scaffold_id"));
                for (String field : orderedFields) header.add("random_" + field);
                writer.write(String.join("\t", header));
                writer.newLine();

                for (AnchorRecord anchor : anchors) {
                    List<String> values = new ArrayList<>();
                    values.add(anchor.anchorId());
                    values.add(anchor.chemblId());
                    values.add(anchor.smiles());
                    values.add(anchor.idcode());
                    values.add(encodeFingerprint(anchor.fingerprintView()));
                    values.add(Integer.toString(anchor.nearestStartingIndex()));
                    values.add(String.format(Locale.ROOT, "%.8f", anchor.maxStartingSimilarity()));
                    values.add(anchor.scaffoldId());
                    Map<String, Double> randomValues = anchor.randomValues();
                    for (String field : orderedFields) {
                        Double value = randomValues.get(field);
                        if (value == null) throw new IOException("anchor is missing random_" + field);
                        values.add(String.format(Locale.ROOT, "%.12f", value));
                    }
                    writer.write(String.join("\t", values));
                    writer.newLine();
                }
            }
        });
    }

    public static LoadedAnchors read(Path source) throws IOException {
        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(
                        new GZIPInputStream(Files.newInputStream(source), 1 << 20),
                        StandardCharsets.UTF_8),
                1 << 20)) {
            String headerLine = reader.readLine();
            if (headerLine == null) throw new IOException("anchor store is empty: " + source);
            String[] header = headerLine.split("\t", -1);
            Map<String, Integer> columns = new LinkedHashMap<>();
            List<String> fieldIds = new ArrayList<>();
            for (int i = 0; i < header.length; i++) {
                columns.put(header[i], i);
                if (header[i].startsWith("random_")) fieldIds.add(header[i].substring("random_".length()));
            }
            for (String required : List.of(
                    "anchor_id", "chembl_id", "smiles", "idcode", "ffp512_hex",
                    "nearest_starting_index", "max_starting_similarity", "scaffold_id")) {
                if (!columns.containsKey(required)) throw new IOException("anchor store is missing column: " + required);
            }

            List<AnchorRecord> anchors = new ArrayList<>();
            String line;
            while ((line = reader.readLine()) != null) {
                String[] values = line.split("\t", -1);
                Map<String, Double> randomValues = new LinkedHashMap<>();
                for (String field : fieldIds) {
                    randomValues.put(field, Double.parseDouble(value(values, columns.get("random_" + field))));
                }
                anchors.add(new AnchorRecord(
                        value(values, columns.get("anchor_id")),
                        value(values, columns.get("chembl_id")),
                        value(values, columns.get("smiles")),
                        value(values, columns.get("idcode")),
                        decodeFingerprint(value(values, columns.get("ffp512_hex"))),
                        Integer.parseInt(value(values, columns.get("nearest_starting_index"))),
                        Double.parseDouble(value(values, columns.get("max_starting_similarity"))),
                        value(values, columns.get("scaffold_id")),
                        randomValues));
            }
            return new LoadedAnchors(List.copyOf(anchors), List.copyOf(fieldIds));
        } catch (NumberFormatException e) {
            throw new IOException("anchor store contains an invalid numeric value: " + source, e);
        }
    }

    static String encodeFingerprint(long[] fingerprint) {
        StringBuilder encoded = new StringBuilder(fingerprint.length * 16);
        for (long word : fingerprint) encoded.append(String.format(Locale.ROOT, "%016x", word));
        return encoded.toString();
    }

    static long[] decodeFingerprint(String encoded) throws IOException {
        if (encoded.isEmpty() || encoded.length() % 16 != 0) {
            throw new IOException("invalid fingerprint encoding length: " + encoded.length());
        }
        long[] fingerprint = new long[encoded.length() / 16];
        try {
            for (int i = 0; i < fingerprint.length; i++) {
                fingerprint[i] = Long.parseUnsignedLong(encoded, i * 16, (i + 1) * 16, 16);
            }
        } catch (NumberFormatException e) {
            throw new IOException("invalid fingerprint encoding", e);
        }
        return fingerprint;
    }

    private static String value(String[] values, int index) throws IOException {
        if (index < 0 || index >= values.length) throw new IOException("truncated anchor row");
        return values[index];
    }

    public record LoadedAnchors(List<AnchorRecord> anchors, List<String> fieldIds) {
        public LoadedAnchors {
            anchors = List.copyOf(anchors);
            fieldIds = List.copyOf(fieldIds);
        }
    }
}
