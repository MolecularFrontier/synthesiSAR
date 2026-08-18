package tech.molecules.synthesisar.oracle;

import com.actelion.research.chem.MolecularFormula;
import com.actelion.research.chem.RingCollection;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.prediction.PropertyCalculator;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

/** Fixed, deliberately small vocabulary available to formula oracles. */
public final class DescriptorRegistry {
    private static final Set<String> NAMES = Set.of(
            "mw", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds",
            "aromatic_rings", "aromatic_fraction", "fraction_csp3",
            "formal_charge", "heavy_atoms", "ring_count"
    );

    private DescriptorRegistry() {}

    public static Set<String> names() {
        return NAMES;
    }

    public static Map<String, Double> calculate(StereoMolecule input) {
        StereoMolecule molecule = input.getCompactCopy();
        molecule.stripSmallFragments();
        molecule.ensureHelperArrays(StereoMolecule.cHelperRings);
        PropertyCalculator properties = new PropertyCalculator(molecule);
        RingCollection rings = molecule.getRingSet();
        int heavyAtoms = 0;
        int aromaticAtoms = 0;
        int carbonAtoms = 0;
        int sp3CarbonAtoms = 0;
        int formalCharge = 0;
        for (int atom = 0; atom < molecule.getAtoms(); atom++) {
            int atomicNumber = molecule.getAtomicNo(atom);
            if (atomicNumber != 1) heavyAtoms++;
            if (molecule.isAromaticAtom(atom)) aromaticAtoms++;
            if (atomicNumber == 6) {
                carbonAtoms++;
                if (!molecule.isAromaticAtom(atom) && molecule.getAtomPi(atom) == 0) sp3CarbonAtoms++;
            }
            formalCharge += molecule.getAtomCharge(atom);
        }
        int aromaticRings = 0;
        for (int ring = 0; ring < rings.getSize(); ring++) if (rings.isAromatic(ring)) aromaticRings++;

        Map<String, Double> result = new LinkedHashMap<>();
        result.put("mw", new MolecularFormula(molecule).getRelativeWeight());
        result.put("clogp", properties.getLogP());
        result.put("tpsa", properties.getPolarSurfaceArea());
        result.put("hbd", (double) properties.getDonorCount());
        result.put("hba", (double) properties.getAcceptorCount());
        result.put("rotatable_bonds", (double) properties.getRotatableBondCount());
        result.put("aromatic_rings", (double) aromaticRings);
        result.put("aromatic_fraction", ratio(aromaticAtoms, heavyAtoms));
        result.put("fraction_csp3", ratio(sp3CarbonAtoms, carbonAtoms));
        result.put("formal_charge", (double) formalCharge);
        result.put("heavy_atoms", (double) heavyAtoms);
        result.put("ring_count", (double) rings.getSize());
        return Collections.unmodifiableMap(result);
    }

    private static double ratio(int numerator, int denominator) {
        return denominator == 0 ? 0.0 : (double) numerator / denominator;
    }
}
