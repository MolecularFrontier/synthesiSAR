package tech.molecules.synthesisar.oracle;

import tech.molecules.synthesisar.chem.OclChemistry;

import java.util.Collection;
import java.util.Comparator;
import java.util.List;
import java.util.PriorityQueue;

/** Fingerprint-local interpolation of frozen hidden anchor values. */
public final class LocalRandomField {
    private final List<Anchor> anchors;
    private final int neighbors;
    private final double kernelWidth;
    private final double calibrationMean;
    private final double calibrationSd;
    private final double amplitude;

    public LocalRandomField(
            Collection<Anchor> anchors,
            int neighbors,
            double kernelWidth,
            double calibrationMean,
            double calibrationSd,
            double amplitude
    ) {
        if (anchors == null || anchors.isEmpty()) throw new IllegalArgumentException("random field requires anchors");
        if (neighbors <= 0) throw new IllegalArgumentException("neighbors must be > 0");
        if (!(kernelWidth > 0)) throw new IllegalArgumentException("kernelWidth must be > 0");
        if (!(calibrationSd > 0)) throw new IllegalArgumentException("calibrationSd must be > 0");
        if (amplitude < 0) throw new IllegalArgumentException("amplitude must be >= 0");
        this.anchors = List.copyOf(anchors);
        this.neighbors = Math.min(neighbors, anchors.size());
        this.kernelWidth = kernelWidth;
        this.calibrationMean = calibrationMean;
        this.calibrationSd = calibrationSd;
        this.amplitude = amplitude;
    }

    public double raw(long[] candidateFfp) {
        PriorityQueue<Neighbor> best = new PriorityQueue<>(Comparator.comparingDouble(Neighbor::similarity));
        for (Anchor anchor : anchors) {
            double similarity = OclChemistry.similarity(candidateFfp, anchor.fingerprint);
            if (best.size() < neighbors) best.add(new Neighbor(similarity, anchor.value()));
            else if (similarity > best.peek().similarity()) {
                best.poll();
                best.add(new Neighbor(similarity, anchor.value()));
            }
        }
        double weighted = 0;
        double weightSum = 0;
        for (Neighbor neighbor : best) {
            double weight = Math.exp((neighbor.similarity() - 1.0) / kernelWidth);
            weighted += weight * neighbor.value();
            weightSum += weight;
        }
        if (!(weightSum > 0)) throw new IllegalStateException("random field weights underflowed; increase kernel_width");
        return weighted / weightSum;
    }

    public double normalized(long[] candidateFfp) {
        return (raw(candidateFfp) - calibrationMean) / calibrationSd;
    }

    public double contribution(long[] candidateFfp) {
        return amplitude * normalized(candidateFfp);
    }

    public record Anchor(String id, long[] fingerprint, double value) {
        public Anchor {
            if (id == null || id.isBlank()) throw new IllegalArgumentException("anchor id is required");
            if (fingerprint == null || fingerprint.length == 0) throw new IllegalArgumentException("anchor fingerprint is required");
            fingerprint = fingerprint.clone();
            if (!Double.isFinite(value)) throw new IllegalArgumentException("anchor value must be finite");
        }

        @Override public long[] fingerprint() { return fingerprint.clone(); }
    }

    private record Neighbor(double similarity, double value) {}
}
