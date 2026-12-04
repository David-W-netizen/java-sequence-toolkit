package bio.seqtools;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Standard genetic code (NCBI translation table 1): codon splitting and DNA to protein translation.
 *
 * <p>The table is built once from a compact 64-character string ordered TCAG x TCAG x TCAG,
 * which replaces a long chain of if/else comparisons with an O(1) map lookup.
 */
public final class GeneticCode {

    private static final String BASES = "TCAG";
    private static final String AMINO_ACIDS =
            "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    private static final Map<String, Character> TABLE;

    static {
        Map<String, Character> t = new HashMap<>();
        int i = 0;
        for (char a : BASES.toCharArray()) {
            for (char b : BASES.toCharArray()) {
                for (char c : BASES.toCharArray()) {
                    t.put("" + a + b + c, AMINO_ACIDS.charAt(i++));
                }
            }
        }
        TABLE = Collections.unmodifiableMap(t);
    }

    private GeneticCode() {
    }

    /** Amino acid for a codon ('*' = stop, 'X' = unknown, e.g. a codon containing N). */
    public static char translateCodon(String codon) {
        return TABLE.getOrDefault(codon.toUpperCase(), 'X');
    }

    /** All complete codons in forward reading frame 1, 2 or 3; a trailing partial codon is discarded. */
    public static List<String> codons(String dna, int frame) {
        if (frame < 1 || frame > 3) {
            throw new IllegalArgumentException("Reading frame must be 1, 2 or 3, got " + frame);
        }
        String s = dna.toUpperCase();
        List<String> codons = new ArrayList<>();
        for (int i = frame - 1; i + 3 <= s.length(); i += 3) {
            codons.add(s.substring(i, i + 3));
        }
        return codons;
    }

    /** Translate a DNA sequence in the given forward frame. */
    public static String translate(String dna, int frame) {
        StringBuilder protein = new StringBuilder();
        for (String codon : codons(dna, frame)) {
            protein.append(translateCodon(codon));
        }
        return protein.toString();
    }

    /** Longest stretch without a stop codon across the three forward frames (a simple ORF finder). */
    public static String longestOpenStretch(String dna) {
        String best = "";
        for (int frame = 1; frame <= 3; frame++) {
            for (String piece : translate(dna, frame).split("\\*")) {
                if (piece.length() > best.length()) {
                    best = piece;
                }
            }
        }
        return best;
    }
}
