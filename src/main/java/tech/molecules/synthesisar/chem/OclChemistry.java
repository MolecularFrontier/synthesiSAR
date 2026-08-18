package tech.molecules.synthesisar.chem;

import com.actelion.research.chem.Canonizer;
import com.actelion.research.chem.IsomericSmilesCreator;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;

public final class OclChemistry {
    private static final DescriptorHandlerLongFFP512 FFP = DescriptorHandlerLongFFP512.getDefaultInstance();

    private OclChemistry() {}

    public static StereoMolecule parseSmiles(String smiles) {
        if (smiles == null || smiles.isBlank()) throw new IllegalArgumentException("SMILES is empty");
        StereoMolecule molecule = new StereoMolecule();
        try {
            new SmilesParser().parse(molecule, smiles);
        } catch (Exception e) {
            throw new IllegalArgumentException("invalid SMILES: " + smiles, e);
        }
        molecule.stripSmallFragments();
        molecule.ensureHelperArrays(StereoMolecule.cHelperCIP);
        return molecule;
    }

    public static String idcode(StereoMolecule molecule) {
        return new Canonizer(molecule).getIDCode();
    }

    public static String canonicalSmiles(StereoMolecule molecule) {
        return new IsomericSmilesCreator(molecule).getSmiles();
    }

    public static long[] fingerprint(StereoMolecule molecule) {
        long[] descriptor = FFP.createDescriptor(molecule);
        if (FFP.calculationFailed(descriptor)) throw new IllegalArgumentException("could not calculate OCL FFP512");
        return descriptor;
    }

    public static double similarity(long[] first, long[] second) {
        return FFP.getSimilarity(first, second);
    }
}
