package bio.seqtools;

import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Regular-expression motif search over protein or DNA sequences.
 *
 * <p>Default pattern: the classic C2H2 zinc-finger cysteine spacing {@code C..C.{17}C..C}
 * (two Cys, 2 residues apart, then 17 residues, then two Cys again).
 */
public final class MotifScanner {

    public static final String ZINC_FINGER = "C..C.{17}C..C";

    /** One motif occurrence; {@code start} is 0-based inclusive, {@code end} exclusive. */
    public static final class Hit {
        public final int start;
        public final int end;
        public final String match;

        Hit(int start, int end, String match) {
            this.start = start;
            this.end = end;
            this.match = match;
        }
    }

    private final Pattern pattern;

    public MotifScanner(String regex) {
        this.pattern = Pattern.compile(regex);
    }

    /** All non-overlapping hits in the sequence. */
    public List<Hit> findAll(String sequence) {
        List<Hit> hits = new ArrayList<>();
        Matcher m = pattern.matcher(sequence);
        while (m.find()) {
            hits.add(new Hit(m.start(), m.end(), m.group()));
        }
        return hits;
    }

    /**
     * Render the sequence in fixed-width lines with a '*' marker row under every residue
     * covered by a hit, so motifs are easy to spot in long sequences.
     */
    public static String highlight(String sequence, List<Hit> hits, int width) {
        StringBuilder out = new StringBuilder();
        for (int lineStart = 0; lineStart < sequence.length(); lineStart += width) {
            int lineEnd = Math.min(lineStart + width, sequence.length());
            out.append(sequence, lineStart, lineEnd).append('\n');
            StringBuilder marks = new StringBuilder();
            boolean any = false;
            for (int pos = lineStart; pos < lineEnd; pos++) {
                boolean inHit = false;
                for (Hit h : hits) {
                    if (pos >= h.start && pos < h.end) {
                        inHit = true;
                        break;
                    }
                }
                marks.append(inHit ? '*' : ' ');
                any |= inHit;
            }
            if (any) {
                out.append(marks.toString().replaceAll("\\s+$", "")).append('\n');
            }
        }
        return out.toString();
    }
}
