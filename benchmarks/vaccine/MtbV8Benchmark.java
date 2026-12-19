import biokt.ProteinAnalysis;
import biokt.antigenicity.AntigenicityPredictor;
import biokt.ProteinSequence;
import biokt.cloning.CodonOptimizer;
import biokt.cloning.CodonUsage;
import biokt.cloning.OptimizedCds;
import biokt.epitope.EpitopeCandidate;
import biokt.epitope.EpitopeFilter;
import biokt.epitope.EpitopePredictor;
import biokt.mhc.MhcIPredictor;
import biokt.solubility.ExpressionSolubility;
import biokt.solubility.ExpressionSolubilityResult;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

/**
 * Rebuilds the MTBV8 multi-epitope vaccine (Andongma et al., Comput Struct Biotechnol J 2023;21:991-1004)
 * and runs the parts of its pipeline that BioKt implements. Everything else in the paper (NetMHCpan,
 * NetMHCIIpan, IFNepitope, VaxiJen, AllerTOP, IEDB, I-TASSER, PSIPRED, ProSA, C-ImmSim, TLR4 docking, ...)
 * is outside BioKt and is listed as not reproduced rather than approximated.
 *
 * Run from the repository root after `gradlew installDist`:
 *   java -cp "biokt/build/install/biokt/lib/*" benchmarks/vaccine/MtbV8Benchmark.java benchmarks/vaccine
 */
public class MtbV8Benchmark {

    static final String PADRE = "AKFVAAWTLKAAA";   // Pan HLA-DR reactive epitope, 13 aa
    static final String LINK_ADJ_PADRE = "EAAAK";   // HBHA -> PADRE
    static final String LINK_HTL = "GPGPG";          // PADRE and between HTL epitopes
    static final String LINK_CTL_HTL = "HEYGAEALERAG"; // HTL -> CTL and CTL -> B-cell
    static final String LINK_CTL = "AAY";            // between CTL epitopes
    static final String LINK_B = "KK";               // between B-cell epitopes
    static final String HIS_TAG = "HHHHHH";

    static final String[] PROTEINS = {"EspA", "Mpt63", "LprA", "PPE18", "EsxA", "EsxB", "LppX", "EspC"};

    /** Values as printed in the paper. Section numbers refer to the article. */
    static final Map<String, Double> PAPER = new LinkedHashMap<>();
    static {
        PAPER.put("construct_length_aa", 933.0);      // 3.3
        PAPER.put("mw_kda", 94.84);                   // 3.4
        PAPER.put("pI", 8.91);                        // 3.4
        PAPER.put("instability_index", 26.44);        // 3.4
        PAPER.put("aliphatic_index", 71.91);          // 3.4
        PAPER.put("gravy", -0.32);                    // 3.4
        PAPER.put("gc_percent", 54.81);               // 3.9
        PAPER.put("cai", 0.99);                       // 3.9 (JCAT)
        PAPER.put("helix_percent", 42.12);            // 3.6 (PSIPRED)
        PAPER.put("strand_percent", 11.79);           // 3.6 (PSIPRED)
        PAPER.put("coil_percent", 46.09);             // 3.6 (PSIPRED)
    }

    static final Map<String, Integer> PAPER_TABLE1_LENGTH = new LinkedHashMap<>();
    static {
        PAPER_TABLE1_LENGTH.put("EspA", 404);
        PAPER_TABLE1_LENGTH.put("Mpt63", 163);
        PAPER_TABLE1_LENGTH.put("LprA", 252);
        PAPER_TABLE1_LENGTH.put("PPE18", 403);
        PAPER_TABLE1_LENGTH.put("EsxA", 97);
        PAPER_TABLE1_LENGTH.put("EsxB", 102);
        PAPER_TABLE1_LENGTH.put("LppX", 239);
        PAPER_TABLE1_LENGTH.put("EspC", 105);
        PAPER_TABLE1_LENGTH.put("HBHA", 205);
    }

    record Epitope(String cls, int order, String peptide) {}
    record Metric(String step, String name, String paper, String biokt, String status, String note) {}

    static final List<Metric> METRICS = new ArrayList<>();
    static final Map<String, String> SEQ = new LinkedHashMap<>();

    public static void main(String[] args) throws IOException {
        Path base = Path.of(args.length > 0 ? args[0] : "benchmarks/vaccine");
        Path out = base.resolve("results");
        Files.createDirectories(out);

        loadSequences(base.resolve("data/uniprot"));
        List<Epitope> epitopes = loadEpitopes(base.resolve("data/paper_table2_epitopes.tsv"));

        // 1. Locate every selected epitope in its source protein.
        Map<Epitope, int[]> located = locateEpitopes(epitopes, out);

        // 2. Component protein lengths against Table 1.
        checkTable1Lengths();

        // 3. Assemble the construct in the order given in Section 2.4 and 3.3.
        String construct = assemble(epitopes);
        boolean withHis = construct.endsWith(HIS_TAG);
        int constructLen = construct.length();
        addMetric("3.3 construct", "length_aa (with His6)", "933", String.valueOf(constructLen),
                constructLen == 933 ? "reproduced" : "differs",
                "Assembly from Table 2 epitopes and Section 2.4 linkers; HBHA = " + SEQ.get("HBHA").length() + " aa from current UniProt");
        writeText(out.resolve("MTBV8_construct.fasta"), ">MTBV8_reconstructed\n" + wrap(construct) + "\n");

        // 4. ProtParam-style properties through BioKt.
        ProteinSequence proteinSeq = new ProteinSequence(construct, "MTBV8", "");
        ProteinAnalysis pa = new ProteinAnalysis(proteinSeq);
        double mwKda = pa.molecularWeight(false) / 1000.0;
        addMetric("3.4 ProtParam", "mw_kda", fmt(PAPER.get("mw_kda")), fmt(mwKda), within(mwKda, PAPER.get("mw_kda"), 0.5), "BioKt ProteinAnalysis.molecularWeight");
        addMetric("3.4 ProtParam", "pI", fmt(PAPER.get("pI")), fmt(pa.isoelectricPoint()), within(pa.isoelectricPoint(), PAPER.get("pI"), 0.1), "BioKt ProteinAnalysis.isoelectricPoint");
        addMetric("3.4 ProtParam", "instability_index", fmt(PAPER.get("instability_index")), fmt(pa.instabilityIndex()), within(pa.instabilityIndex(), PAPER.get("instability_index"), 1.0), "BioKt ProteinAnalysis.instabilityIndex");
        addMetric("3.4 ProtParam", "gravy", fmt(PAPER.get("gravy")), fmt(pa.gravy("KyteDoolitle")), within(pa.gravy("KyteDoolitle"), PAPER.get("gravy"), 0.02), "BioKt ProteinAnalysis.gravy (Kyte-Doolittle)");
        double aliphatic = aliphaticIndex(pa.getCounts(), construct.length());
        addMetric("3.4 ProtParam", "aliphatic_index", fmt(PAPER.get("aliphatic_index")), fmt(aliphatic), within(aliphatic, PAPER.get("aliphatic_index"), 0.5),
                "Not a BioKt function; computed in this driver from the standard ProtParam formula");

        // 5. Secondary structure: BioKt returns composition fractions, not a PSIPRED prediction.
        List<Double> ss = pa.secondaryStructureFractions();
        addMetric("3.6 secondary", "helix_percent (EMALK composition)", fmt(PAPER.get("helix_percent")), fmt(ss.get(0) * 100), "not_comparable",
                "BioKt is composition-only; paper used PSIPRED 4.0");
        addMetric("3.6 secondary", "coil_percent (NPGSD composition)", fmt(PAPER.get("coil_percent")), fmt(ss.get(1) * 100), "not_comparable",
                "BioKt is composition-only; paper used PSIPRED 4.0");
        addMetric("3.6 secondary", "strand_percent (VIYFWLT composition)", fmt(PAPER.get("strand_percent")), fmt(ss.get(2) * 100), "not_comparable",
                "BioKt is composition-only; paper used PSIPRED 4.0");

        // 6. Expression solubility (E. coli, composition model). Paper used proteinSol, a different metric.
        ExpressionSolubilityResult sol = ExpressionSolubility.INSTANCE.predict(proteinSeq);
        boolean solubleBiokt = sol.getPredictedClass().name().equals("SOLUBLE");
        addMetric("3.4 solubility", "E. coli expression class (same question: soluble in E. coli)", "soluble (proteinSol 0.54)",
                sol.getPredictedClass().name() + " (margin " + fmt(sol.getMargin()) + ")", solubleBiokt ? "agrees" : "disagrees",
                "Different models, same question; paper's proteinSol is a probability and BioKt returns a class");

        // 7. B-cell epitope heuristic: how well does BioKt's Parker-window predictor cover the paper's 10 B-cell epitopes?
        bcellBenchmark(epitopes, located, out);

        // 8. Codon optimization for E. coli with the BioKt E. coli table (14-CDS sample, flagged as unreliable by BioKt).
        codonBenchmark(proteinSeq, out);

        // 8. BioKt MHC class I PSSM predictor: do the paper's CTL epitopes rank above background 9-mers?
        mhcBenchmark(epitopes, out);

        // 9. BioKt proxy antigenicity model on the eight candidates (held out of training) and the construct.
        antigenicityBenchmark(out);

        // Out-of-scope steps, recorded explicitly.
        for (String item : new String[]{
                "HTL MHC-II binding (NetMHCIIpan-4.0, 15-mers)",
                "IFN-gamma inducing epitopes (IFNepitope)",
                "Antigenicity as VaxiJen 2.0 defines it (paper reports 0.97 for MTBV8; BioKt proxy model reported above instead)",
                "Allergenicity (AllerTOP 2.0)",
                "Immunogenicity (IEDB class I)",
                "Disorder (DISOPRED3; paper reports 27.11%)",
                "Secondary structure by PSIPRED 4.0 (composition proxy above is not equivalent)",
                "Tertiary structure (I-TASSER), refinement (ModRefiner, GalaxyRefine), validation (ProSA-web, PROCHECK, MolProbity, ERRAT)",
                "TLR4 docking (PatchDock, FireDock; paper reports -40.28 global energy) and PRODIGY (-8.6 kcal/mol)",
                "Normal-mode and MD analysis (iMODS) on the vaccine structure",
                "Immune simulation (C-ImmSim)",
                "Signal peptide removal (SignalP 5.0, TargetP 2.0)",
                "Discontinuous B-cell epitopes (ElliPro; no structure available)",
                "Cloning simulation into pET-28a(+) (vector sequence not in repo)"}) {
            METRICS.add(new Metric("out-of-scope", item, "reported", "-", "not_reproduced", "Not implemented in BioKt"));
        }

        writeMetrics(out.resolve("metrics.tsv"));
        printSummary();
    }

    // ---------- loading ----------

    static void loadSequences(Path dir) throws IOException {
        for (String name : PROTEINS) {
            SEQ.put(name, fastaSequence(dir.resolve(name + ".fasta")));
        }
        SEQ.put("HBHA", fastaSequence(dir.resolve("HBHA.fasta")));
    }

    static String fastaSequence(Path f) throws IOException {
        return Files.readAllLines(f).stream().filter(l -> !l.startsWith(">")).map(String::trim)
                .collect(Collectors.joining()).toUpperCase();
    }

    static List<Epitope> loadEpitopes(Path f) throws IOException {
        List<Epitope> list = new ArrayList<>();
        List<String> lines = Files.readAllLines(f);
        for (String line : lines.subList(1, lines.size())) {
            String[] p = line.split("\t");
            list.add(new Epitope(p[0], Integer.parseInt(p[1]), p[2]));
        }
        return list;
    }

    // ---------- steps ----------

    static Map<Epitope, int[]> locateEpitopes(List<Epitope> epitopes, Path out) throws IOException {
        Map<Epitope, int[]> located = new LinkedHashMap<>();
        List<String> rows = new ArrayList<>();
        rows.add("class\torder\tpeptide\tlength\tsource_protein\tstart_1based\thits");
        int unique = 0;
        for (Epitope e : epitopes) {
            List<String> hitNames = new ArrayList<>();
            int start = -1;
            for (Map.Entry<String, String> s : SEQ.entrySet()) {
                if (s.getKey().equals("HBHA")) continue;
                int idx = s.getValue().indexOf(e.peptide());
                if (idx >= 0) {
                    hitNames.add(s.getKey());
                    start = idx + 1;
                    located.put(e, new int[]{idx, hitNames.size()});
                }
            }
            if (hitNames.size() == 1) unique++;
            String protein = hitNames.isEmpty() ? "none" : String.join("|", hitNames);
            rows.add(e.cls() + "\t" + e.order() + "\t" + e.peptide() + "\t" + e.peptide().length() + "\t" + protein + "\t" + start + "\t" + hitNames.size());
        }
        writeText(out.resolve("epitope_locations.tsv"), String.join("\n", rows) + "\n");
        addMetric("3.1-3.3 epitopes", "epitopes found in exactly one source protein", "41 of 41", unique + " of " + epitopes.size(),
                unique == epitopes.size() ? "reproduced" : "differs", "Search of UniProt sequences; the paper's extracted table labels were inconsistent, so proteins are assigned by sequence");
        return located;
    }

    static void checkTable1Lengths() {
        for (Map.Entry<String, Integer> t : PAPER_TABLE1_LENGTH.entrySet()) {
            int current = SEQ.get(t.getKey()).length();
            addMetric("Table 1 lengths", t.getKey() + " length_aa", String.valueOf(t.getValue()), String.valueOf(current),
                    current == t.getValue() ? "reproduced" : "differs", "Paper value vs current UniProt sequence");
        }
    }

    static String assemble(List<Epitope> epitopes) {
        List<String> htl = byClass(epitopes, "HTL");
        List<String> ctl = byClass(epitopes, "CTL");
        List<String> bc = byClass(epitopes, "Bcell");
        StringBuilder sb = new StringBuilder();
        sb.append(SEQ.get("HBHA")).append(LINK_ADJ_PADRE).append(PADRE).append(LINK_HTL);
        sb.append(String.join(LINK_HTL, htl));
        sb.append(LINK_CTL_HTL);
        sb.append(String.join(LINK_CTL, ctl));
        sb.append(LINK_CTL_HTL);
        sb.append(String.join(LINK_B, bc));
        sb.append(HIS_TAG);
        return sb.toString();
    }

    static List<String> byClass(List<Epitope> epitopes, String cls) {
        return epitopes.stream().filter(e -> e.cls().equals(cls)).map(Epitope::peptide).collect(Collectors.toList());
    }

    static double aliphaticIndex(Map<Character, Integer> counts, int n) {
        double a = 100.0 * counts.getOrDefault('A', 0) / n;
        double v = 100.0 * counts.getOrDefault('V', 0) / n;
        double i = 100.0 * counts.getOrDefault('I', 0) / n;
        double l = 100.0 * counts.getOrDefault('L', 0) / n;
        return a + 2.9 * v + 3.9 * (i + l);
    }

    static void bcellBenchmark(List<Epitope> epitopes, Map<Epitope, int[]> located, Path out) throws IOException {
        // Per-protein BioKt candidates, filtered with BioKt defaults (length 5-25, membrane exclusion, overlap removal).
        EpitopeFilter filter = new EpitopeFilter(5, 25, Double.NEGATIVE_INFINITY, true, false, true);
        Map<String, boolean[]> covered = new LinkedHashMap<>();
        List<String> rows = new ArrayList<>();
        rows.add("protein\tcandidate_start_1based\tcandidate_end_1based\tlength\tmean_score\tsequence");
        long totalResidues = 0, coveredResidues = 0;
        long windows16 = 0, windows16Hit = 0;
        for (String name : PROTEINS) {
            ProteinSequence seq = new ProteinSequence(SEQ.get(name), name, "");
            List<EpitopeCandidate> cands = EpitopePredictor.INSTANCE.predict(seq, 7, 1.0, "Parker");
            List<EpitopeCandidate> kept = filter.apply(seq, cands);
            boolean[] cov = new boolean[seq.getLength()];
            for (EpitopeCandidate c : kept) {
                for (int i = c.getRange().getFirst(); i <= c.getRange().getLast(); i++) cov[i] = true;
                rows.add(name + "\t" + (c.getRange().getFirst() + 1) + "\t" + (c.getRange().getLast() + 1) + "\t"
                        + c.getSequence().length() + "\t" + fmt(c.getScore()) + "\t" + c.getSequence());
            }
            covered.put(name, cov);
            for (boolean b : cov) { totalResidues++; if (b) coveredResidues++; }
            int len = SEQ.get(name).length();
            for (int s = 0; s + 16 <= len; s++) {
                windows16++;
                if (fractionCovered(cov, s, 16) >= 0.5) windows16Hit++;
            }
        }
        writeText(out.resolve("bcell_candidates.tsv"), String.join("\n", rows) + "\n");

        int hits = 0;
        List<String> perEpi = new ArrayList<>();
        perEpi.add("order\tpeptide\tsource_protein\tstart_1based\tcovered_fraction\thit");
        for (Epitope e : epitopes) {
            if (!e.cls().equals("Bcell")) continue;
            int[] loc = located.get(e);
            if (loc == null) continue;
            String name = PROTEINS[0];
            for (String p : PROTEINS) if (SEQ.get(p).contains(e.peptide())) { name = p; break; }
            boolean[] cov = covered.get(name);
            int s = SEQ.get(name).indexOf(e.peptide());
            double f = fractionCovered(cov, s, 16);
            boolean hit = f >= 0.5;
            if (hit) hits++;
            perEpi.add(e.order() + "\t" + e.peptide() + "\t" + name + "\t" + (s + 1) + "\t" + fmt(f) + "\t" + hit);
        }
        writeText(out.resolve("bcell_per_epitope.tsv"), String.join("\n", perEpi) + "\n");

        double recall = hits / 10.0;
        double background = windows16 == 0 ? 0 : (double) windows16Hit / windows16;
        double proteinCoverage = totalResidues == 0 ? 0 : (double) coveredResidues / totalResidues;
        addMetric("3.2 B-cell", "recall of paper's 10 B-cell 16-mers (>=50% covered by BioKt candidates)", "n/a (paper used ABCpred + BepiPred)",
                hits + " of 10 (" + fmt(recall) + ")", recall < background ? "below_background" : "above_background",
                "BioKt candidates are a Parker hydrophilicity heuristic; n = 10, so the estimate is very uncertain");
        addMetric("3.2 B-cell", "background rate: all 16-mer windows in the 8 proteins with >=50% coverage", "-",
                fmt(background) + " (" + windows16Hit + " of " + windows16 + ")", "baseline",
                "Chance level for a random 16-mer under the same BioKt candidate set");
        addMetric("3.2 B-cell", "residue coverage by BioKt candidates across the 8 proteins", "-", fmt(proteinCoverage), "baseline", "");
    }

    /** Best 9-mer score of a peptide: maximum over its 9-residue windows and the five paper alleles. */
    static double bestScore(String peptide, List<String> alleles) {
        double best = Double.NEGATIVE_INFINITY;
        for (int s = 0; s + MhcIPredictor.PEPTIDE_LENGTH <= peptide.length(); s++) {
            String window = peptide.substring(s, s + MhcIPredictor.PEPTIDE_LENGTH);
            for (String a : alleles) {
                best = Math.max(best, MhcIPredictor.INSTANCE.score(a, window));
            }
        }
        return best;
    }

    static void mhcBenchmark(List<Epitope> epitopes, Path out) throws IOException {
        List<String> alleles = MhcIPredictor.INSTANCE.getAlleles();
        List<Double> background = new ArrayList<>();
        for (String name : PROTEINS) {
            String seq = SEQ.get(name);
            for (int s = 0; s + MhcIPredictor.PEPTIDE_LENGTH <= seq.length(); s++) {
                background.add(bestScore(seq.substring(s, s + MhcIPredictor.PEPTIDE_LENGTH), alleles));
            }
        }
        background.sort(null);

        List<String> rows = new ArrayList<>();
        rows.add("order\tpeptide\tlength\tbest_score\tbackground_percentile");
        List<Double> ctlScores = new ArrayList<>();
        for (Epitope e : epitopes) {
            if (!e.cls().equals("CTL")) continue;
            double best = bestScore(e.peptide(), alleles);
            ctlScores.add(best);
            // Fraction of background windows scoring at or below this CTL.
            int below = 0;
            for (double b : background) if (b <= best) below++;
            double pct = (double) below / background.size();
            rows.add(e.order() + "\t" + e.peptide() + "\t" + e.peptide().length() + "\t" + fmt(best) + "\t" + fmt(pct));
        }
        writeText(out.resolve("mhc1_ctl_ranking.tsv"), String.join("\n", rows) + "\n");

        // AUC = probability a random CTL outscores a random background window (Mann-Whitney).
        double greater = 0, ties = 0;
        for (double c : ctlScores) {
            for (double b : background) {
                if (c > b) greater++;
                else if (c == b) ties++;
            }
        }
        double auc = (greater + 0.5 * ties) / ((double) ctlScores.size() * background.size());
        long aboveMedian = ctlScores.stream().filter(c -> c > background.get(background.size() / 2)).count();

        addMetric("3.2 CTL (BioKt MHC-I PSSM)",
                "AUC: paper's 15 CTL vs all 9-mers in the 8 proteins (best over 5 alleles)",
                "n/a (NetMHCpan % rank)", fmt(auc), auc > 0.6 ? "above_chance" : "near_chance",
                "Paper CTLs were chosen by NetMHCpan with antigenicity and immunogenicity filters, so this is not a like-for-like test. Background windows include the paper's own CTLs.");
        addMetric("3.2 CTL (BioKt MHC-I PSSM)",
                "paper CTLs scoring above background median", "-",
                aboveMedian + " of " + ctlScores.size(), "info", "Background median score: " + fmt(background.get(background.size() / 2)));
    }

    static void antigenicityBenchmark(Path out) throws IOException {
        List<String> rows = new ArrayList<>();
        rows.add("protein\tlength\tprobability\tpredicted_antigen");
        int predictedCandidates = 0;
        for (String name : PROTEINS) {
            String seq = SEQ.get(name);
            double p = AntigenicityPredictor.INSTANCE.probability(seq);
            boolean pos = p >= 0.5;
            if (pos) predictedCandidates++;
            rows.add(name + "\t" + seq.length() + "\t" + fmt(p) + "\t" + (pos ? 1 : 0));
        }
        String construct = readConstruct(out);
        double pc = AntigenicityPredictor.INSTANCE.probability(construct);
        rows.add("MTBV8_construct\t" + construct.length() + "\t" + fmt(pc) + "\t" + (pc >= 0.5 ? 1 : 0));
        writeText(out.resolve("antigenicity_candidates_biokt.tsv"), String.join("\n", rows) + "\n");

        addMetric("3.4 antigenicity (BioKt proxy)",
                "candidate proteins predicted antigenic (of 8)", "8 (VaxiJen threshold 0.4)",
                predictedCandidates + " of 8", predictedCandidates == 8 ? "agrees" : "disagrees",
                "Proxy labels: positive = contains a positive IEDB peptide; candidates held out of training");
        addMetric("3.4 antigenicity (BioKt proxy)",
                "MTBV8 construct probability", "0.97 (VaxiJen, threshold 0.4)", fmt(pc),
                pc >= 0.5 ? "agrees" : "disagrees",
                "Different models and scales; both call the construct antigenic");
    }

    static String readConstruct(Path out) throws IOException {
        return Files.readAllLines(out.resolve("MTBV8_construct.fasta")).stream()
                .filter(l -> !l.startsWith(">")).map(String::trim).collect(Collectors.joining());
    }

    static double fractionCovered(boolean[] cov, int start, int len) {
        int c = 0;
        for (int i = start; i < start + len; i++) if (cov[i]) c++;
        return (double) c / len;
    }

    static void codonBenchmark(ProteinSequence construct, Path out) throws IOException {
        CodonUsage ecoli = CodonUsage.Companion.getECOLI_K12_SMALL_SAMPLE();
        List<String> avoid = List.of("CCATGG", "CTCGAG"); // NcoI and XhoI (Section 2.14)
        OptimizedCds r = CodonOptimizer.INSTANCE.optimize(construct, ecoli, avoid, true);
        int avoidHits = 0;
        for (String a : avoid) avoidHits += countOccurrences(r.getDna(), a);
        writeText(out.resolve("MTBV8_codon_optimized_ecoli.fasta"), ">MTBV8_ecoli_cds\n" + wrap(r.getDna()) + "\n");
        addMetric("3.9 codon", "gc_percent", fmt(PAPER.get("gc_percent")), fmt(r.getGcFraction() * 100), within(r.getGcFraction() * 100, PAPER.get("gc_percent"), 0.5),
                "BioKt CodonOptimizer, E. coli table flagged as unreliable (" + ecoli.getCodonCount() + " codons)");
        addMetric("3.9 codon", "cai", fmt(PAPER.get("cai")), fmt(r.getCai()), "inconclusive",
                "Paper used JCAT; BioKt CAI is against the 14-CDS E. coli sample table, so agreement is not evidence");
        addMetric("3.9 codon", "NcoI/XhoI sites in CDS", "0", String.valueOf(avoidHits), avoidHits == 0 ? "reproduced" : "differs", "Hard constraint in CodonOptimizer");
        addMetric("3.9 codon", "warnings", "-", String.join(" | ", r.getWarnings()), "info", "");
    }

    // ---------- helpers ----------

    static int countOccurrences(String s, String p) {
        int c = 0, i = 0;
        while ((i = s.indexOf(p, i)) >= 0) { c++; i++; }
        return c;
    }

    static String within(double value, double paper, double tol) {
        return Math.abs(value - paper) <= tol ? "reproduced" : "differs";
    }

    static void addMetric(String step, String name, String paper, String biokt, String status, String note) {
        METRICS.add(new Metric(step, name, paper, biokt, status, note));
    }

    static String fmt(double v) {
        return String.format(java.util.Locale.ROOT, "%.4f", v);
    }

    static String wrap(String s) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < s.length(); i += 60) sb.append(s, i, Math.min(s.length(), i + 60)).append('\n');
        return sb.toString().trim();
    }

    static void writeText(Path p, String text) throws IOException {
        Files.writeString(p, text);
    }

    static void writeMetrics(Path p) throws IOException {
        List<String> lines = new ArrayList<>();
        lines.add("step\tmetric\tpaper\tbiokt\tstatus\tnote");
        for (Metric m : METRICS) {
            lines.add(m.step() + "\t" + m.name() + "\t" + m.paper() + "\t" + m.biokt() + "\t" + m.status() + "\t" + m.note());
        }
        writeText(p, String.join("\n", lines) + "\n");
    }

    static void printSummary() {
        System.out.println("step\tmetric\tpaper\tbiokt\tstatus");
        for (Metric m : METRICS) {
            System.out.println(m.step() + "\t" + m.name() + "\t" + m.paper() + "\t" + m.biokt() + "\t" + m.status());
        }
    }
}
