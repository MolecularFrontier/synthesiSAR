package tech.molecules.synthesisar.oracle;

import org.junit.jupiter.api.Test;
import tech.molecules.synthesisar.config.WorldSpec;

import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

class PhesaConsensusOracleTest {
    @Test
    void pureBestMatchCreatesIndependentActivityIslands() {
        WorldSpec.Consensus consensus = new WorldSpec.Consensus(0.0, 0.0, 1.0, 0.1);
        assertEquals(0.8, PhesaConsensusOracle.combine(List.of(0.2, 0.8, 0.4), consensus), 1.0e-12);
    }

    @Test
    void weightedConsensusIsNormalized() {
        WorldSpec.Consensus consensus = new WorldSpec.Consensus(1.0, 0.0, 1.0, 0.1);
        assertEquals(0.65, PhesaConsensusOracle.combine(List.of(0.2, 0.8), consensus), 1.0e-12);
    }

    @Test
    void rankedBridgeCapsExactMatchesAndRewardsDeepConsensus() {
        WorldSpec.Consensus consensus = rankedBridge();

        assertEquals(1.7522,
                PhesaConsensusOracle.combine(List.of(1.0, 0.56, 0.44, 0.38, 0.36, 0.35), consensus),
                1.0e-12);
        assertEquals(3.035,
                PhesaConsensusOracle.combine(List.of(0.80, 0.70, 0.65, 0.60, 0.55, 0.30), consensus),
                1.0e-12);
    }

    @Test
    void rankedBridgeRequiresEveryConfiguredRank() {
        WorldSpec.Consensus consensus = rankedBridge();
        org.junit.jupiter.api.Assertions.assertThrows(IllegalArgumentException.class,
                () -> PhesaConsensusOracle.combine(List.of(0.8, 0.7, 0.6, 0.5), consensus));
    }

    private static WorldSpec.Consensus rankedBridge() {
        return new WorldSpec.Consensus(
                "ranked_bridge", null, null, null, null, 0.75,
                List.of(new WorldSpec.RankWeight(1, 1.5), new WorldSpec.RankWeight(2, 1.0)),
                new WorldSpec.Bridge(List.of(3, 4, 5), 0.40, 2.0, 2.0, 4.0));
    }
}
