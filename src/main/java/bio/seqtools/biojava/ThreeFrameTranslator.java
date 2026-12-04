package bio.seqtools.biojava;

import java.io.BufferedReader;
import java.nio.file.Files;
import java.nio.file.Paths;

import org.biojava.bio.seq.GeneticCodes;
import org.biojava.bio.symbol.SymbolList;
import org.biojavax.bio.seq.RichSequence;
import org.biojavax.bio.seq.RichSequenceIterator;

/**
 * Translate every DNA record in a FASTA file in the three forward reading frames using
 * BioJava's {@code GeneticCodes.transcribe/translate}, trimming each frame to a multiple of 3.
 *
 * <p>Cross-checked in the test suite against the hand-written {@link bio.seqtools.GeneticCode}.
 */
public final class ThreeFrameTranslator {

    private ThreeFrameTranslator() {
    }

    /** Protein for one forward frame (1-3). BioJava SymbolLists are 1-indexed. */
    public static String translateFrame(SymbolList dna, int frame) throws Exception {
        int start = frame;
        int usable = (dna.length() - (frame - 1)) / 3 * 3;
        if (usable == 0) {
            return "";
        }
        SymbolList frameSeq = dna.subList(start, start + usable - 1);
        return GeneticCodes.translate(GeneticCodes.transcribe(frameSeq)).seqString();
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 1) {
            System.err.println("usage: ThreeFrameTranslator <file.fasta>");
            System.exit(1);
        }
        try (BufferedReader br = Files.newBufferedReader(Paths.get(args[0]))) {
            RichSequenceIterator it = RichSequence.IOTools.readFastaDNA(br, null);
            while (it.hasNext()) {
                RichSequence s = it.nextRichSequence();
                System.out.println(">" + s.getName() + "  (" + s.length() + " bp)");
                for (int frame = 1; frame <= 3; frame++) {
                    System.out.println("  frame " + frame + ": " + translateFrame(s, frame));
                }
            }
        }
    }
}
