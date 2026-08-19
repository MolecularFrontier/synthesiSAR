package tech.molecules.synthesisar.world;

import tech.molecules.synthesisar.chem.OclChemistry;
import tech.molecules.synthesisar.config.WorldSpec;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

/** Calibrates all hidden fields while sharing the expensive nearest-neighbor search. */
public final class HiddenFieldCalibrator {
    private HiddenFieldCalibrator() {}

    public static Map<String, Calibration> calibrate(
            List<AnchorRecord> anchors,
            Map<String, WorldSpec.HiddenField> fields,
            int requestedSamples
    ) {
        if (anchors == null || anchors.isEmpty()) throw new IllegalArgumentException("anchors are required");
        if (fields == null || fields.isEmpty()) return Map.of();
        int samples = Math.min(Math.max(2, requestedSamples), anchors.size());
        int maximumNeighbors = fields.values().stream()
                .mapToInt(WorldSpec.HiddenField::neighbors)
                .max().orElseThrow();
        maximumNeighbors = Math.min(maximumNeighbors, anchors.size());

        Map<String, RunningStats> statistics = new LinkedHashMap<>();
        for (String field : fields.keySet()) statistics.put(field, new RunningStats());

        for (int sample = 0; sample < samples; sample++) {
            int queryIndex = (int) (((long) sample * anchors.size()) / samples);
            long[] query = anchors.get(queryIndex).fingerprintView();
            List<Neighbor> neighbors = nearest(query, anchors, maximumNeighbors);
            for (var entry : fields.entrySet()) {
                double raw = interpolate(neighbors, anchors, entry.getKey(), entry.getValue());
                statistics.get(entry.getKey()).add(raw);
            }
        }

        Map<String, Calibration> result = new LinkedHashMap<>();
        for (var entry : statistics.entrySet()) {
            double standardDeviation = entry.getValue().populationStandardDeviation();
            if (!(standardDeviation > 1.0e-12)) {
                throw new IllegalStateException("hidden field '" + entry.getKey() + "' has zero calibration variance");
            }
            result.put(entry.getKey(), new Calibration(
                    entry.getValue().mean(), standardDeviation, entry.getValue().count()));
        }
        return Map.copyOf(result);
    }

    private static List<Neighbor> nearest(long[] query, List<AnchorRecord> anchors, int count) {
        PriorityQueue<Neighbor> best = new PriorityQueue<>(Comparator.comparingDouble(Neighbor::similarity));
        for (int index = 0; index < anchors.size(); index++) {
            double similarity = OclChemistry.similarity(query, anchors.get(index).fingerprintView());
            Neighbor candidate = new Neighbor(index, similarity);
            if (best.size() < count) best.add(candidate);
            else if (similarity > best.peek().similarity()) {
                best.poll();
                best.add(candidate);
            }
        }
        List<Neighbor> ordered = new ArrayList<>(best);
        ordered.sort(Comparator.comparingDouble(Neighbor::similarity).reversed());
        return ordered;
    }

    private static double interpolate(
            List<Neighbor> ordered,
            List<AnchorRecord> anchors,
            String fieldId,
            WorldSpec.HiddenField field
    ) {
        int count = Math.min(field.neighbors(), ordered.size());
        double weighted = 0;
        double weightSum = 0;
        for (int i = 0; i < count; i++) {
            Neighbor neighbor = ordered.get(i);
            double weight = Math.exp((neighbor.similarity() - 1.0) / field.kernelWidth());
            Double value = anchors.get(neighbor.anchorIndex()).randomValues().get(fieldId);
            if (value == null) throw new IllegalArgumentException("anchor is missing hidden value for " + fieldId);
            weighted += weight * value;
            weightSum += weight;
        }
        if (!(weightSum > 0)) throw new IllegalStateException("hidden-field weights underflowed for " + fieldId);
        return weighted / weightSum;
    }

    private record Neighbor(int anchorIndex, double similarity) {}

    private static final class RunningStats {
        private int count;
        private double mean;
        private double sumSquaredDeviation;

        private void add(double value) {
            count++;
            double delta = value - mean;
            mean += delta / count;
            sumSquaredDeviation += delta * (value - mean);
        }

        private int count() {
            return count;
        }

        private double mean() {
            return mean;
        }

        private double populationStandardDeviation() {
            return Math.sqrt(sumSquaredDeviation / count);
        }
    }

    public record Calibration(double mean, double standardDeviation, int samples) {}
}
