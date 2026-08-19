package tech.molecules.synthesisar.cli;

import tech.molecules.synthesisar.config.WorldLoader;
import tech.molecules.synthesisar.config.WorldSpec;
import tech.molecules.synthesisar.oracle.DescriptorRegistry;
import tech.molecules.synthesisar.oracle.FormulaOraclePlan;
import tech.molecules.synthesisar.world.WorldGenerator;

import java.nio.file.Path;

public final class SynthesiSarCli {
    private SynthesiSarCli() {}

    public static void main(String[] args) throws Exception {
        if (args.length == 2 && "validate".equals(args[0])) {
            validate(Path.of(args[1]));
            return;
        }
        if (args.length == 2 && "generate".equals(args[0])) {
            generate(Path.of(args[1]), false);
            return;
        }
        if (args.length == 3 && "generate".equals(args[0]) && "--force".equals(args[1])) {
            generate(Path.of(args[2]), true);
            return;
        }
        usage();
        System.exit(2);
    }

    private static void validate(Path path) throws Exception {
        WorldSpec world = new WorldLoader().load(path);
        FormulaOraclePlan plan = FormulaOraclePlan.compile(world.endpoints(), DescriptorRegistry.names());
        System.out.printf("Valid SynthesiSAR %s world '%s' (%d starting compounds, %d assays).%n",
                world.synthesisarVersion(), world.project().name(),
                world.startingCompounds().size(), world.assays().size());
        System.out.println("Formula evaluation order: " + plan.evaluationOrder());
    }

    private static void generate(Path path, boolean force) throws Exception {
        WorldGenerator.GenerationResult result =
                new WorldGenerator(System.out::println).generate(path, force);
        System.out.printf(
                "Generated %,d anchors and %d initial measurements.%nResolved world: %s%nPublic state: %s%n",
                result.anchorCount(),
                result.initialMeasurementCount(),
                result.resolvedWorld(),
                result.stateDirectory());
    }

    private static void usage() {
        System.err.println("Usage: synthesisar validate <world.yaml>");
        System.err.println("   or: synthesisar generate [--force] <world.yaml>");
    }
}
