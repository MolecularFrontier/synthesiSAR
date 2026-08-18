package tech.molecules.synthesisar.oracle;

import com.actelion.research.chem.StereoMolecule;
import tech.molecules.synthesisar.config.WorldSpec;
import tech.molecules.synthesisar.formula.Expression;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Compiled dependency DAG for descriptor-based endpoints. */
public final class FormulaOraclePlan {
    private final List<FormulaEndpoint> evaluationOrder;

    private FormulaOraclePlan(List<FormulaEndpoint> evaluationOrder) {
        this.evaluationOrder = List.copyOf(evaluationOrder);
    }

    public static FormulaOraclePlan compile(Map<String, WorldSpec.Endpoint> endpoints, Set<String> descriptors) {
        Map<String, FormulaEndpoint> formulas = new LinkedHashMap<>();
        for (var entry : endpoints.entrySet()) {
            WorldSpec.Endpoint endpoint = entry.getValue();
            if (endpoint != null && endpoint.oracle() != null && "formula".equals(endpoint.oracle().type())) {
                Expression expression;
                try {
                    expression = Expression.compile(endpoint.oracle().expression());
                } catch (IllegalArgumentException e) {
                    throw new IllegalArgumentException("endpoint '" + entry.getKey() + "': " + e.getMessage(), e);
                }
                formulas.put(entry.getKey(), new FormulaEndpoint(entry.getKey(), expression));
            }
        }
        for (FormulaEndpoint endpoint : formulas.values()) {
            for (String variable : endpoint.expression().variables()) {
                if (!descriptors.contains(variable) && !formulas.containsKey(variable)) {
                    throw new IllegalArgumentException("endpoint '" + endpoint.id() + "' uses unknown variable '" + variable + "'");
                }
            }
        }
        List<FormulaEndpoint> order = new ArrayList<>();
        Set<String> permanent = new HashSet<>();
        Set<String> temporary = new HashSet<>();
        for (String id : formulas.keySet()) visit(id, formulas, permanent, temporary, order);
        return new FormulaOraclePlan(order);
    }

    public List<String> evaluationOrder() {
        return evaluationOrder.stream().map(FormulaEndpoint::id).toList();
    }

    public Map<String, Double> evaluate(StereoMolecule molecule) {
        Map<String, Double> values = new HashMap<>(DescriptorRegistry.calculate(molecule));
        Map<String, Double> endpoints = new LinkedHashMap<>();
        for (FormulaEndpoint endpoint : evaluationOrder) {
            double value = endpoint.expression().evaluate(values);
            values.put(endpoint.id(), value);
            endpoints.put(endpoint.id(), value);
        }
        return Collections.unmodifiableMap(endpoints);
    }

    private static void visit(
            String id,
            Map<String, FormulaEndpoint> formulas,
            Set<String> permanent,
            Set<String> temporary,
            List<FormulaEndpoint> order
    ) {
        if (permanent.contains(id)) return;
        if (!temporary.add(id)) throw new IllegalArgumentException("formula endpoint dependency cycle contains '" + id + "'");
        FormulaEndpoint endpoint = formulas.get(id);
        for (String variable : endpoint.expression().variables()) {
            if (formulas.containsKey(variable)) visit(variable, formulas, permanent, temporary, order);
        }
        temporary.remove(id);
        permanent.add(id);
        order.add(endpoint);
    }

    private record FormulaEndpoint(String id, Expression expression) {}
}
