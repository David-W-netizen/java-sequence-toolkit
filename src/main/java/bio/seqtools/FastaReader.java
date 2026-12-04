package bio.seqtools;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Minimal FASTA parser: multi-line records, blank lines tolerated. */
public final class FastaReader {

    /** A parsed record: identifier, full header line (without '>') and sequence. */
    public static final class Record {
        public final String id;
        public final String header;
        public final String sequence;

        Record(String id, String header, String sequence) {
            this.id = id;
            this.header = header;
            this.sequence = sequence;
        }
    }

    private FastaReader() {
    }

    /**
     * Read all records. The ID is the header text up to the first '|' or whitespace,
     * e.g. {@code >by05e12.y1|BF727444} gives ID {@code by05e12.y1}.
     */
    public static List<Record> read(Path path) throws IOException {
        List<Record> records = new ArrayList<>();
        try (BufferedReader br = Files.newBufferedReader(path)) {
            String header = null;
            StringBuilder seq = new StringBuilder();
            String line;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty()) {
                    continue;
                }
                if (line.startsWith(">")) {
                    if (header != null) {
                        records.add(toRecord(header, seq));
                    }
                    header = line.substring(1);
                    seq.setLength(0);
                } else {
                    seq.append(line);
                }
            }
            if (header != null) {
                records.add(toRecord(header, seq));
            }
        }
        return records;
    }

    /** Read DNA records into an insertion-ordered map keyed by ID, for O(1) lookup. */
    public static Map<String, DNA> readDnaById(Path path) throws IOException {
        Map<String, DNA> byId = new LinkedHashMap<>();
        for (Record r : read(path)) {
            byId.put(r.id, new DNA(r.id, r.sequence));
        }
        return byId;
    }

    private static Record toRecord(String header, StringBuilder seq) {
        String id = header.split("[|\\s]", 2)[0];
        return new Record(id, header, seq.toString().toUpperCase());
    }
}
