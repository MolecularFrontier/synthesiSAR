package tech.molecules.synthesisar.world;

import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.PropertyNamingStrategies;
import com.fasterxml.jackson.databind.json.JsonMapper;
import com.fasterxml.jackson.dataformat.yaml.YAMLFactory;

import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HexFormat;

final class GeneratedFiles {
    private GeneratedFiles() {}

    static ObjectMapper jsonMapper() {
        return JsonMapper.builder()
                .propertyNamingStrategy(PropertyNamingStrategies.SNAKE_CASE)
                .build()
                .findAndRegisterModules();
    }

    static ObjectMapper yamlMapper() {
        return JsonMapper.builder(new YAMLFactory())
                .propertyNamingStrategy(PropertyNamingStrategies.SNAKE_CASE)
                .build()
                .findAndRegisterModules();
    }

    static void writeJson(Path destination, Object value) throws IOException {
        atomicWrite(destination, output -> jsonMapper().writerWithDefaultPrettyPrinter().writeValue(output, value));
    }

    static void writeYaml(Path destination, Object value) throws IOException {
        atomicWrite(destination, output -> yamlMapper().writeValue(output, value));
    }

    static void atomicWrite(Path destination, OutputWriter writer) throws IOException {
        Files.createDirectories(destination.toAbsolutePath().normalize().getParent());
        Path temporary = Files.createTempFile(
                destination.toAbsolutePath().normalize().getParent(),
                "." + destination.getFileName() + ".",
                ".tmp");
        boolean completed = false;
        try (OutputStream output = Files.newOutputStream(temporary)) {
            writer.write(output);
            completed = true;
        } finally {
            if (!completed) Files.deleteIfExists(temporary);
        }
        moveIntoPlace(temporary, destination);
    }

    static String sha256(Path path) throws IOException {
        MessageDigest digest;
        try {
            digest = MessageDigest.getInstance("SHA-256");
        } catch (NoSuchAlgorithmException e) {
            throw new IllegalStateException("SHA-256 is unavailable", e);
        }
        try (var input = Files.newInputStream(path)) {
            byte[] buffer = new byte[1 << 20];
            int read;
            while ((read = input.read(buffer)) >= 0) {
                if (read > 0) digest.update(buffer, 0, read);
            }
        }
        return HexFormat.of().formatHex(digest.digest());
    }

    private static void moveIntoPlace(Path temporary, Path destination) throws IOException {
        try {
            Files.move(temporary, destination,
                    StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
        } catch (AtomicMoveNotSupportedException ignored) {
            Files.move(temporary, destination, StandardCopyOption.REPLACE_EXISTING);
        }
    }

    @FunctionalInterface
    interface OutputWriter {
        void write(OutputStream output) throws IOException;
    }
}
