package tech.molecules.synthesisar.config;

import java.util.List;

public final class WorldValidationException extends IllegalArgumentException {
    private final List<String> problems;

    public WorldValidationException(List<String> problems) {
        super("Invalid world specification:\n - " + String.join("\n - ", problems));
        this.problems = List.copyOf(problems);
    }

    public List<String> problems() {
        return problems;
    }
}
