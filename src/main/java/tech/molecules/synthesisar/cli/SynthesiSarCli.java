package tech.molecules.synthesisar.cli;

import tech.molecules.synthesisar.config.WorldLoader;
import tech.molecules.synthesisar.config.WorldSpec;
import tech.molecules.synthesisar.oracle.DescriptorRegistry;
import tech.molecules.synthesisar.oracle.FormulaOraclePlan;

import java.nio.file.Path;

public final class SynthesiSarCli {
    private SynthesiSarCli() {}

    public static void main(String[] args) throws Exception {
        if (args.length != 2 || !"validate".equals(args[0])) {
            System.err.println("Usage: synthesisar validate <world.yaml>");
            System.exit(2);
        }
        Path path = Path.of(args[1]);
        WorldSpec world = new WorldLoader().load(path);
        FormulaOraclePlan plan = FormulaOraclePlan.compile(world.endpoints(), DescriptorRegistry.names());
        System.out.printf("Valid SynthesiSAR %s world '%s' (%d starting compounds, %d assays).%n",
                world.synthesisarVersion(), world.project().name(), world.startingCompounds().size(), world.assays().size());
        System.out.println("Formula evaluation order: " + plan.evaluationOrder());
    }
}
