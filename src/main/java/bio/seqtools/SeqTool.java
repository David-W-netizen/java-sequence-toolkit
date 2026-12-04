package bio.seqtools;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.List;
import java.util.Map;

/**
 * Command-line entry point.
 *
 * <pre>
 *   seqtool stats     &lt;fasta&gt;                 per-record length, GC%, validity
 *   seqtool translate &lt;fasta|raw-seq-file&gt;    codons + protein for 3 forward frames
 *   seqtool lookup    &lt;fasta&gt; &lt;id&gt;...         print records by ID (warns on unknown IDs)
 *   seqtool motif     &lt;fasta&gt; [regex]         find motifs (default: C2H2 zinc finger)
 * </pre>
 */
public final class SeqTool {

    private SeqTool() {
    }

    public static void main(String[] args) throws IOException {
        if (args.length < 2) {
            usage();
            System.exit(1);
        }
        Path file = Paths.get(args[1]);
        switch (args[0]) {
            case "stats":
                stats(file);
                break;
            case "translate":
                translate(file);
                break;
            case "lookup":
                lookup(file, java.util.Arrays.copyOfRange(args, 2, args.length));
                break;
            case "motif":
                motif(file, args.length > 2 ? args[2] : MotifScanner.ZINC_FINGER);
                break;
            default:
                usage();
                System.exit(1);
        }
    }

    private static void stats(Path fasta) throws IOException {
        System.out.printf("%-14s %8s %7s %s%n", "id", "length", "GC%", "valid");
        for (DNA d : FastaReader.readDnaById(fasta).values()) {
            System.out.printf("%-14s %8d %7.2f %s%n", d.getId(), d.length(), d.gcPercent(), d.isValid());
        }
    }

    private static void translate(Path file) throws IOException {
        List<FastaReader.Record> records = Files.readString(file).trim().startsWith(">")
                ? FastaReader.read(file)
                : List.of(new FastaReader.Record(file.getFileName().toString(), "",
                        Files.readString(file).replaceAll("\\s+", "").toUpperCase()));
        for (FastaReader.Record r : records) {
            System.out.println(">" + r.id + "\n" + r.sequence);
            for (int frame = 1; frame <= 3; frame++) {
                List<String> codons = GeneticCode.codons(r.sequence, frame);
                StringBuilder aa = new StringBuilder();
                for (String c : codons) {
                    aa.append(' ').append(GeneticCode.translateCodon(c)).append("  ");
                }
                System.out.println("\nReading frame #" + frame);
                System.out.println(String.join(" ", codons));
                System.out.println(aa.toString().stripTrailing());
            }
            System.out.println();
        }
    }

    private static void lookup(Path fasta, String[] ids) throws IOException {
        Map<String, DNA> byId = FastaReader.readDnaById(fasta);
        for (String id : ids) {
            DNA d = byId.get(id);
            System.out.print(d != null ? d.toFasta(50) : "The sequence id: " + id + " is not in the file.\n");
        }
    }

    private static void motif(Path fasta, String regex) throws IOException {
        MotifScanner scanner = new MotifScanner(regex);
        int withHits = 0;
        List<FastaReader.Record> records = FastaReader.read(fasta);
        for (FastaReader.Record r : records) {
            List<MotifScanner.Hit> hits = scanner.findAll(r.sequence);
            if (hits.isEmpty()) {
                continue;
            }
            withHits++;
            System.out.println(">" + r.header);
            for (MotifScanner.Hit h : hits) {
                System.out.printf("  motif %s at %d-%d%n", h.match, h.start + 1, h.end);
            }
            System.out.print(MotifScanner.highlight(r.sequence, hits, 60));
            System.out.println();
        }
        System.out.printf("%d of %d sequences contain /%s/%n", withHits, records.size(), regex);
    }

    private static void usage() {
        System.err.println("usage: seqtool <stats|translate|lookup|motif> <file> [args]");
    }
}
