package bio.seqtools.biojava;

import java.io.BufferedReader;
import java.nio.file.Files;
import java.nio.file.Paths;

import org.biojavax.bio.seq.RichSequence;
import org.biojavax.bio.seq.RichSequenceIterator;

/**
 * Parse a multi-record GenBank file with BioJava and print accession, length and definition
 * for each record, then the sequence.
 *
 * <p>Usage: {@code java -cp target/seqtools.jar bio.seqtools.biojava.GenBankSummary data/genbank_records.gb}
 */
public final class GenBankSummary {

    private GenBankSummary() {
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 1) {
            System.err.println("usage: GenBankSummary <file.gb>");
            System.exit(1);
        }
        int count = 0;
        try (BufferedReader br = Files.newBufferedReader(Paths.get(args[0]))) {
            RichSequenceIterator it = RichSequence.IOTools.readGenbankDNA(br, null);
            while (it.hasNext()) {
                RichSequence s = it.nextRichSequence();
                count++;
                System.out.printf("%s | %d bp | %s%n", s.getAccession(), s.length(),
                        s.getDescription().replaceAll("\\s+", " "));
            }
        }
        System.out.println("# records read: " + count);
    }
}
