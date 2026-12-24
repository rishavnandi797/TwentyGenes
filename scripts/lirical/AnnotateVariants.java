// Offline gene + consequence for variants, from the Jannovar transcript files that ship with LIRICAL.
//
//   annotate <hg38 .ser> <in.tsv> <out.tsv>             in : chrom pos ref alt   (chrom without "chr", 1-based)
//                                                       out: chrom pos ref alt gene consequence hgvsc hgvsp
//   lift <hg19 .ser> <hg38 .ser> <in.tsv> <out.tsv>     GRCh37 -> GRCh38 through matching transcript exons
//                                                       (exons +/- 50 bp only); out: in-columns + hg38 pos
import de.charite.compbio.jannovar.annotation.*;
import de.charite.compbio.jannovar.annotation.builders.AnnotationBuilderOptions;
import de.charite.compbio.jannovar.data.*;
import de.charite.compbio.jannovar.reference.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

public class AnnotateVariants {
    public static void main(String[] a) throws Exception {
        ((ch.qos.logback.classic.Logger) org.slf4j.LoggerFactory.getLogger("ROOT")).setLevel(ch.qos.logback.classic.Level.WARN);
        if (a[0].equals("annotate")) annotate(a); else lift(a);
    }

    static void annotate(String[] a) throws Exception {
        JannovarData d = new JannovarDataSerializer(a[1]).load();
        VariantAnnotator va = new VariantAnnotator(d.getRefDict(), d.getChromosomes(), new AnnotationBuilderOptions());
        int n = 0, bad = 0;
        try (BufferedReader in = Files.newBufferedReader(Path.of(a[2])); PrintWriter out = new PrintWriter(Files.newBufferedWriter(Path.of(a[3])))) {
            for (String line; (line = in.readLine()) != null; ) {
                String[] f = line.split("\t");
                Integer chr = d.getRefDict().getContigNameToID().get(f[0]);
                n++;
                if (chr == null) { bad++; continue; }
                try {
                    VariantAnnotations r = va.buildAnnotations(new GenomeVariant(
                            new GenomePosition(d.getRefDict(), Strand.FWD, chr, Integer.parseInt(f[1]), PositionType.ONE_BASED), f[2], f[3]));
                    Annotation h = r.getHighestImpactAnnotation();
                    if (h == null || h.getTranscript() == null || h.getMostPathogenicVarType() == null) continue;
                    out.println(line + "\t" + h.getTranscript().getGeneSymbol() + "\t" + h.getMostPathogenicVarType().getSequenceOntologyTerm()
                            + "\t" + h.getTranscript().getAccession() + ":" + h.getCDSNTChangeStr() + "\t" + h.getProteinChangeStr(de.charite.compbio.jannovar.hgvs.AminoAcidCode.THREE_LETTER));
                } catch (Exception e) { bad++; }
            }
        }
        System.err.printf("%d variants, %d could not be annotated%n", n, bad);
    }

    static void lift(String[] a) throws Exception {
        JannovarData o = new JannovarDataSerializer(a[1]).load(), w = new JannovarDataSerializer(a[2]).load();
        Map<String, TranscriptModel> byAcc = new HashMap<>();
        for (TranscriptModel t : w.getTmByAccession().values()) byAcc.put(t.getAccession().split("\\.")[0] + "@" + t.getChr(), t);
        // exon blocks: {hg19 begin, hg19 end, shift}, forward strand, 0-based, by chromosome
        Map<Integer, List<int[]>> blocks = new HashMap<>();
        for (TranscriptModel t : o.getTmByAccession().values()) {
            TranscriptModel u = byAcc.get(t.getAccession().split("\\.")[0] + "@" + t.getChr());
            if (u == null || u.getStrand() != t.getStrand() || u.getExonRegions().size() != t.getExonRegions().size()) continue;
            for (int i = 0; i < t.getExonRegions().size(); i++) {
                GenomeInterval x = t.getExonRegions().get(i).withStrand(Strand.FWD), y = u.getExonRegions().get(i).withStrand(Strand.FWD);
                if (x.length() != y.length()) continue;
                blocks.computeIfAbsent(t.getChr(), k -> new ArrayList<>()).add(new int[]{x.getBeginPos() - 50, x.getEndPos() + 50, y.getBeginPos() - x.getBeginPos()});
            }
        }
        Map<Integer, Map<Integer, List<int[]>>> bins = new HashMap<>();
        blocks.forEach((c, l) -> { for (int[] b : l) for (int k = b[0] >> 14; k <= b[1] >> 14; k++)
            bins.computeIfAbsent(c, z -> new HashMap<>()).computeIfAbsent(k, z -> new ArrayList<>()).add(b); });
        int n = 0, ok = 0, clash = 0;
        try (BufferedReader in = Files.newBufferedReader(Path.of(a[3])); PrintWriter out = new PrintWriter(Files.newBufferedWriter(Path.of(a[4])))) {
            for (String line; (line = in.readLine()) != null; ) {
                String[] f = line.split("\t");
                Integer chr = o.getRefDict().getContigNameToID().get(f[0]);
                n++;
                if (chr == null) continue;
                int p = Integer.parseInt(f[1]) - 1;
                Set<Integer> shifts = new HashSet<>();
                for (int[] b : bins.getOrDefault(chr, Map.of()).getOrDefault(p >> 14, List.of())) if (b[0] <= p && p < b[1]) shifts.add(b[2]);
                if (shifts.size() > 1) clash++;
                if (shifts.size() != 1) continue;
                out.println(line + "\t" + (p + 1 + shifts.iterator().next()));
                ok++;
            }
        }
        System.err.printf("%d variants, %d lifted, %d ambiguous%n", n, ok, clash);
    }
}
