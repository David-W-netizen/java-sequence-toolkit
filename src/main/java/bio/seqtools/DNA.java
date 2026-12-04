package bio.seqtools;

import java.util.Objects;
import java.util.regex.Pattern;

/**
 * An immutable DNA sequence record (identifier + sequence) with basic analysis methods.
 */
public final class DNA {

    private static final Pattern VALID = Pattern.compile("[ACGTN]*");

    private final String id;
    private final String sequence;

    public DNA(String id, String sequence) {
        this.id = Objects.requireNonNull(id, "id");
        this.sequence = Objects.requireNonNull(sequence, "sequence").replaceAll("\\s+", "").toUpperCase();
    }

    public String getId() {
        return id;
    }

    public String getSequence() {
        return sequence;
    }

    public int length() {
        return sequence.length();
    }

    /** True if the sequence contains only A, C, G, T (and N for unknown bases). */
    public boolean isValid() {
        return VALID.matcher(sequence).matches();
    }

    /** Number of occurrences of a single base (case-insensitive). */
    public int baseCount(char base) {
        char b = Character.toUpperCase(base);
        int count = 0;
        for (int i = 0; i < sequence.length(); i++) {
            if (sequence.charAt(i) == b) {
                count++;
            }
        }
        return count;
    }

    /** GC content as a percentage (0-100). */
    public double gcPercent() {
        return sequence.isEmpty() ? 0.0 : 100.0 * (baseCount('G') + baseCount('C')) / sequence.length();
    }

    /** Reverse complement (A<->T, C<->G, N stays N). */
    public DNA reverseComplement() {
        StringBuilder rc = new StringBuilder(sequence.length());
        for (int i = sequence.length() - 1; i >= 0; i--) {
            switch (sequence.charAt(i)) {
                case 'A': rc.append('T'); break;
                case 'T': rc.append('A'); break;
                case 'C': rc.append('G'); break;
                case 'G': rc.append('C'); break;
                default:  rc.append('N');
            }
        }
        return new DNA(id + "_rc", rc.toString());
    }

    /** FASTA representation, wrapped at {@code width} characters per line. */
    public String toFasta(int width) {
        StringBuilder sb = new StringBuilder(">").append(id).append('\n');
        for (int i = 0; i < sequence.length(); i += width) {
            sb.append(sequence, i, Math.min(i + width, sequence.length())).append('\n');
        }
        return sb.toString();
    }

    @Override
    public String toString() {
        return String.format("DNA[id=%s, length=%d]", id, length());
    }
}
