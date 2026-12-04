package bio.seqtools;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.List;
import java.util.Map;

import org.biojava.bio.seq.DNATools;
import org.junit.jupiter.api.Test;

import bio.seqtools.biojava.ThreeFrameTranslator;

class SeqToolsTest {

    private static final Path DATA = Paths.get("data");

    @Test
    void dnaValidationAndCounts() {
        DNA d = new DNA("x", "acgt gc\n");
        assertEquals("ACGTGC", d.getSequence());
        assertTrue(d.isValid());
        assertFalse(new DNA("bad", "ACGU").isValid());
        assertEquals(2, d.baseCount('g'));
        assertEquals(66.67, d.gcPercent(), 0.01);
    }

    @Test
    void reverseComplement() {
        assertEquals("NGCAT", new DNA("x", "ATGCN").reverseComplement().getSequence());
    }

    @Test
    void codonsPerFrame() {
        String seq = "TCAGCGAGATGGGAAAGATCACCTTCTTCGAGGACCGAGGCTTCCAGGGC";
        assertEquals(List.of("TCA", "GCG", "AGA"), GeneticCode.codons(seq, 1).subList(0, 3));
        assertEquals(16, GeneticCode.codons(seq, 1).size());   // trailing partial codon dropped
        assertEquals("CAG", GeneticCode.codons(seq, 2).get(0));
        assertEquals("AGC", GeneticCode.codons(seq, 3).get(0));
        assertThrows(IllegalArgumentException.class, () -> GeneticCode.codons(seq, 4));
    }

    @Test
    void geneticCodeCoversAll64Codons() {
        String b = "ACGT";
        int stops = 0;
        for (char x : b.toCharArray()) {
            for (char y : b.toCharArray()) {
                for (char z : b.toCharArray()) {
                    char aa = GeneticCode.translateCodon("" + x + y + z);
                    assertTrue(aa != 'X');
                    if (aa == '*') {
                        stops++;
                    }
                }
            }
        }
        assertEquals(3, stops);
        assertEquals('M', GeneticCode.translateCodon("ATG"));
        assertEquals('X', GeneticCode.translateCodon("ANG"));
        assertEquals("MA*", GeneticCode.translate("ATGGCCTAA", 1));
    }

    @Test
    void handWrittenTranslationAgreesWithBioJava() throws Exception {
        for (DNA d : FastaReader.readDnaById(DATA.resolve("est_clones.fasta")).values()) {
            for (int frame = 1; frame <= 3; frame++) {
                String ours = GeneticCode.translate(d.getSequence(), frame);
                String bj = ThreeFrameTranslator.translateFrame(DNATools.createDNA(d.getSequence()), frame);
                assertEquals(bj.toUpperCase(), ours, d.getId() + " frame " + frame);
            }
        }
    }

    @Test
    void fastaParsingAndLookup() throws Exception {
        Map<String, DNA> byId = FastaReader.readDnaById(DATA.resolve("est_clones.fasta"));
        assertEquals(6, byId.size());
        assertTrue(byId.containsKey("by05e12.y1"));
        assertTrue(byId.get("by05e12.y1").getSequence().startsWith("CCGCCGTGCGCCCAGCC"));
        assertFalse(byId.containsKey("nar08h02.q2"));
    }

    @Test
    void zincFingerMotif() {
        String protein = "MAAA" + "CPEC" + "GKSFSQSSNLQKHQRTH" + "TGEK" + "PFQC";
        // C..C then 17 residues then C..C
        String seq = "MAAACPECGKSFSQSSNLQKHQRTHCGKCLL";
        List<MotifScanner.Hit> hits = new MotifScanner(MotifScanner.ZINC_FINGER).findAll(seq);
        assertEquals(1, hits.size());
        assertEquals(4, hits.get(0).start);
        assertEquals("CPECGKSFSQSSNLQKHQRTHCGKC", hits.get(0).match);
        assertTrue(new MotifScanner(MotifScanner.ZINC_FINGER).findAll(protein.replace('C', 'A')).isEmpty());
        assertTrue(MotifScanner.highlight(seq, hits, 60).contains("*************************"));
    }

    @Test
    void longestOpenStretch() {
        assertEquals("MAK", GeneticCode.longestOpenStretch("ATGGCAAAATAA"));
    }
}
