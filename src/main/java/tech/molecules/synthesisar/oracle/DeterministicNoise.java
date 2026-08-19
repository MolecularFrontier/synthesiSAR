package tech.molecules.synthesisar.oracle;

import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;

/** Stable keyed values: adding another endpoint or anchor does not perturb existing values. */
public final class DeterministicNoise {
    private DeterministicNoise() {}

    public static long stableLong(long projectSeed, String namespace, String key) {
        return ByteBuffer.wrap(digest(projectSeed, namespace, key), 0, Long.BYTES).getLong();
    }

    public static double gaussian(long projectSeed, String endpointId, String anchorId) {
        byte[] digest = digest(projectSeed, endpointId, anchorId);
        long first = ByteBuffer.wrap(digest, 0, Long.BYTES).getLong();
        long second = ByteBuffer.wrap(digest, Long.BYTES, Long.BYTES).getLong();
        double u1 = openUnitInterval(first);
        double u2 = openUnitInterval(second);
        return Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
    }

    private static byte[] digest(long seed, String endpointId, String anchorId) {
        try {
            MessageDigest sha256 = MessageDigest.getInstance("SHA-256");
            sha256.update(ByteBuffer.allocate(Long.BYTES).putLong(seed).array());
            sha256.update((byte) 0);
            sha256.update(endpointId.getBytes(StandardCharsets.UTF_8));
            sha256.update((byte) 0);
            sha256.update(anchorId.getBytes(StandardCharsets.UTF_8));
            return sha256.digest();
        } catch (NoSuchAlgorithmException e) {
            throw new IllegalStateException("SHA-256 is unavailable", e);
        }
    }

    private static double openUnitInterval(long bits) {
        long mantissa = bits >>> 11;
        return (mantissa + 0.5) * 0x1.0p-53;
    }
}
