package tech.molecules.synthesisar.formula;

import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** A small arithmetic expression language for hidden oracle formulas. */
public final class Expression {
    private final String source;
    private final Node root;
    private final Set<String> variables;

    private Expression(String source, Node root, Set<String> variables) {
        this.source = source;
        this.root = root;
        this.variables = Set.copyOf(variables);
    }

    public static Expression compile(String source) {
        if (source == null || source.isBlank()) throw new IllegalArgumentException("formula expression is empty");
        Parser parser = new Parser(source);
        Node root = parser.parse();
        return new Expression(source, root, parser.variables);
    }

    public double evaluate(Map<String, Double> values) {
        double result = root.evaluate(values);
        if (!Double.isFinite(result)) {
            throw new IllegalArgumentException("formula produced a non-finite value: " + source);
        }
        return result;
    }

    public Set<String> variables() {
        return variables;
    }

    private sealed interface Node permits Constant, Variable, Unary, Binary, Function {
        double evaluate(Map<String, Double> values);
    }

    private record Constant(double value) implements Node {
        @Override public double evaluate(Map<String, Double> values) { return value; }
    }

    private record Variable(String name) implements Node {
        @Override public double evaluate(Map<String, Double> values) {
            Double value = values.get(name);
            if (value == null) throw new IllegalArgumentException("missing formula variable: " + name);
            return value;
        }
    }

    private record Unary(char operator, Node operand) implements Node {
        @Override public double evaluate(Map<String, Double> values) {
            double value = operand.evaluate(values);
            return operator == '-' ? -value : value;
        }
    }

    private record Binary(char operator, Node left, Node right) implements Node {
        @Override public double evaluate(Map<String, Double> values) {
            double a = left.evaluate(values);
            double b = right.evaluate(values);
            return switch (operator) {
                case '+' -> a + b;
                case '-' -> a - b;
                case '*' -> a * b;
                case '/' -> a / b;
                case '^' -> Math.pow(a, b);
                default -> throw new IllegalStateException("unknown operator: " + operator);
            };
        }
    }

    private record Function(String name, List<Node> arguments) implements Node {
        @Override public double evaluate(Map<String, Double> values) {
            double[] args = arguments.stream().mapToDouble(node -> node.evaluate(values)).toArray();
            return switch (name) {
                case "abs" -> unary(args, Math::abs);
                case "exp" -> unary(args, Math::exp);
                case "log" -> unary(args, Math::log);
                case "sqrt" -> unary(args, Math::sqrt);
                case "min" -> binary(args, Math::min);
                case "max" -> binary(args, Math::max);
                case "pow" -> binary(args, Math::pow);
                case "clip" -> clip(args);
                default -> throw new IllegalStateException("unknown function: " + name);
            };
        }

        private static double unary(double[] args, java.util.function.DoubleUnaryOperator fn) {
            requireArity(args, 1);
            return fn.applyAsDouble(args[0]);
        }

        private static double binary(double[] args, java.util.function.DoubleBinaryOperator fn) {
            requireArity(args, 2);
            return fn.applyAsDouble(args[0], args[1]);
        }

        private static double clip(double[] args) {
            requireArity(args, 3);
            if (args[1] > args[2]) throw new IllegalArgumentException("clip minimum exceeds maximum");
            return Math.max(args[1], Math.min(args[2], args[0]));
        }

        private static void requireArity(double[] args, int expected) {
            if (args.length != expected) throw new IllegalArgumentException("function expected " + expected + " arguments");
        }
    }

    private static final class Parser {
        private static final Set<String> FUNCTIONS = Set.of("abs", "min", "max", "pow", "exp", "log", "sqrt", "clip");
        private final String source;
        private final Set<String> variables = new LinkedHashSet<>();
        private int position;

        private Parser(String source) {
            this.source = source;
        }

        private Node parse() {
            Node node = expression();
            whitespace();
            if (position != source.length()) error("unexpected character '" + source.charAt(position) + "'");
            return node;
        }

        private Node expression() {
            Node node = term();
            while (true) {
                whitespace();
                if (take('+')) node = new Binary('+', node, term());
                else if (take('-')) node = new Binary('-', node, term());
                else return node;
            }
        }

        private Node term() {
            Node node = power();
            while (true) {
                whitespace();
                if (take('*')) node = new Binary('*', node, power());
                else if (take('/')) node = new Binary('/', node, power());
                else return node;
            }
        }

        private Node power() {
            Node left = unary();
            whitespace();
            return take('^') ? new Binary('^', left, power()) : left;
        }

        private Node unary() {
            whitespace();
            if (take('+')) return new Unary('+', unary());
            if (take('-')) return new Unary('-', unary());
            return primary();
        }

        private Node primary() {
            whitespace();
            if (take('(')) {
                Node node = expression();
                whitespace();
                expect(')');
                return node;
            }
            if (position < source.length() && (Character.isDigit(source.charAt(position)) || source.charAt(position) == '.')) {
                return number();
            }
            if (position < source.length() && isIdentifierStart(source.charAt(position))) {
                String name = identifier();
                whitespace();
                if (take('(')) return function(name);
                variables.add(name);
                return new Variable(name);
            }
            error("expected a number, variable, or '('");
            return null;
        }

        private Node number() {
            int start = position;
            boolean exponent = false;
            while (position < source.length()) {
                char c = source.charAt(position);
                if (Character.isDigit(c) || c == '.') position++;
                else if ((c == 'e' || c == 'E') && !exponent) {
                    exponent = true;
                    position++;
                    if (position < source.length() && (source.charAt(position) == '+' || source.charAt(position) == '-')) position++;
                } else break;
            }
            try {
                return new Constant(Double.parseDouble(source.substring(start, position)));
            } catch (NumberFormatException e) {
                error("invalid number");
                return null;
            }
        }

        private Node function(String name) {
            if (!FUNCTIONS.contains(name)) error("function is not allowed: " + name);
            List<Node> arguments = new ArrayList<>();
            whitespace();
            if (!take(')')) {
                do {
                    arguments.add(expression());
                    whitespace();
                } while (take(','));
                expect(')');
            }
            int expected = name.equals("clip") ? 3 : Set.of("min", "max", "pow").contains(name) ? 2 : 1;
            if (arguments.size() != expected) error(name + " expects " + expected + " arguments");
            return new Function(name, List.copyOf(arguments));
        }

        private String identifier() {
            int start = position++;
            while (position < source.length() && isIdentifierPart(source.charAt(position))) position++;
            return source.substring(start, position);
        }

        private void whitespace() {
            while (position < source.length() && Character.isWhitespace(source.charAt(position))) position++;
        }

        private boolean take(char expected) {
            if (position < source.length() && source.charAt(position) == expected) {
                position++;
                return true;
            }
            return false;
        }

        private void expect(char expected) {
            if (!take(expected)) error("expected '" + expected + "'");
        }

        private void error(String message) {
            throw new IllegalArgumentException(message + " at offset " + position + " in formula: " + source);
        }

        private static boolean isIdentifierStart(char c) { return Character.isLetter(c) || c == '_'; }
        private static boolean isIdentifierPart(char c) { return Character.isLetterOrDigit(c) || c == '_'; }
    }
}
