package tech.molecules.synthesisar.formula;

import org.junit.jupiter.api.Test;

import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

class ExpressionTest {
    @Test
    void evaluatesTheCompleteSafeVocabulary() {
        Expression expression = Expression.compile(
                "clip(pow(x, 2) + abs(y) + min(2, 3) + max(4, 1) + sqrt(9) + log(exp(1)), 0, 100)"
        );

        assertEquals(15.0, expression.evaluate(Map.of("x", 2.0, "y", -1.0)), 1e-12);
    }

    @Test
    void parsesScientificNotationAndRightAssociativePower() {
        Expression expression = Expression.compile("1e-3 + 2^3^2");
        assertEquals(512.001, expression.evaluate(Map.of()), 1e-12);
    }

    @Test
    void rejectsUnapprovedFunctionsAndMissingVariables() {
        assertThrows(IllegalArgumentException.class, () -> Expression.compile("java(x)"));
        assertThrows(IllegalArgumentException.class, () -> Expression.compile("x + 1").evaluate(Map.of()));
    }
}
