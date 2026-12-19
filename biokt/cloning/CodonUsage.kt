package biokt.cloning

/** Host codon usage: per-thousand frequencies for all 64 codons (stops use '*' as amino acid).
 * Codons are stored in DNA alphabet (T, not U).
 */
class CodonUsage private constructor(
    val name: String,
    val source: String,
    /** Number of codons the table was computed from; small values make frequencies unreliable. */
    val codonCount: Long,
    private val frequency: Map<String, Double>,
    private val aminoAcid: Map<String, Char>
) {
    init {
        require(frequency.size == 64) { "Expected 64 codons, found ${frequency.size}" }
        require(frequency.values.all { it.isFinite() && it >= 0 }) { "Frequencies must be non-negative" }
        val usedAminoAcids = aminoAcid.entries.groupBy({ it.value }, { frequency.getValue(it.key) })
        require(usedAminoAcids.values.all { freqs -> freqs.any { it > 0 } }) {
            "Every amino acid needs at least one codon with positive frequency"
        }
    }

    fun frequency(codon: String): Double = frequency[codon] ?: throw IllegalArgumentException("Unknown codon: $codon")
    fun aminoAcid(codon: String): Char = aminoAcid.getValue(codon)

    /** Synonymous codons for [aa] (or stops for '*'), most frequent first. */
    fun synonyms(aa: Char): List<String> =
        aminoAcid.entries.filter { it.value == aa }.map { it.key }.sortedByDescending { frequency.getValue(it) }

    /** Relative adaptiveness w = freq / freq(most used synonym). 1.0 for the preferred codon. */
    fun relativeAdaptiveness(codon: String): Double {
        val best = synonyms(aminoAcid(codon)).maxOf { frequency.getValue(it) }
        return frequency.getValue(codon) / best
    }

    companion object {
        private val standardAmino: Map<String, Char> by lazy {
            biokt.CodonTables.STANDARD.let { t ->
                val bases = "TCAG"
                buildMap {
                    for (a in bases) for (b in bases) for (c in bases) {
                        val codon = "$a$b$c"
                        put(codon, t.translate(codon))
                    }
                }
            }
        }

        /** Parses lines of "CODON AMINO_ACID FREQ_PER_1000 [COUNT]" (U or T accepted). Blank lines and
         * lines starting with '#' are ignored. The amino acid column is validated against the standard code.
         */
        fun parse(name: String, source: String, codonCount: Long, text: String): CodonUsage {
            val freq = mutableMapOf<String, Double>()
            val aa = mutableMapOf<String, Char>()
            for (raw in text.lines()) {
                val line = raw.trim()
                if (line.isEmpty() || line.startsWith("#")) continue
                val f = line.split(Regex("\\s+"))
                require(f.size >= 3) { "Bad codon usage line: $raw" }
                val codon = f[0].uppercase().replace('U', 'T')
                require(codon.length == 3 && codon.all { it in "ACGT" }) { "Bad codon: ${f[0]}" }
                val amino = f[1].single()
                require(standardAmino[codon] == amino) { "Codon $codon is not $amino in the standard code" }
                require(codon !in freq) { "Duplicate codon $codon" }
                freq[codon] = f[2].toDouble()
                aa[codon] = amino
            }
            return CodonUsage(name, source, codonCount, freq, aa)
        }

        /** Homo sapiens, Kazusa Codon Usage Database (taxonomy 9606, gbpri): 93,487 CDS, 40,662,582 codons. */
        val HUMAN: CodonUsage by lazy {
            parse(
                "Homo sapiens", "Kazusa Codon Usage Database, species=9606 (gbpri: 93487 CDS)", 40662582L,
                """
                AAA K 24.4
                AAC N 19.1
                AAG K 31.9
                AAT N 17.0
                ACA T 15.1
                ACC T 18.9
                ACG T 6.1
                ACT T 13.1
                AGA R 12.2
                AGC S 19.5
                AGG R 12.0
                AGT S 12.1
                ATA I 7.5
                ATC I 20.8
                ATG M 22.0
                ATT I 16.0
                CAA Q 12.3
                CAC H 15.1
                CAG Q 34.2
                CAT H 10.9
                CCA P 16.9
                CCC P 19.8
                CCG P 6.9
                CCT P 17.5
                CGA R 6.2
                CGC R 10.4
                CGG R 11.4
                CGT R 4.5
                CTA L 7.2
                CTC L 19.6
                CTG L 39.6
                CTT L 13.2
                GAA E 29.0
                GAC D 25.1
                GAG E 39.6
                GAT D 21.8
                GCA A 15.8
                GCC A 27.7
                GCG A 7.4
                GCT A 18.4
                GGA G 16.5
                GGC G 22.2
                GGG G 16.5
                GGT G 10.8
                GTA V 7.1
                GTC V 14.5
                GTG V 28.1
                GTT V 11.0
                TAA * 1.0
                TAC Y 15.3
                TAG * 0.8
                TAT Y 12.2
                TCA S 12.2
                TCC S 17.7
                TCG S 4.4
                TCT S 15.2
                TGA * 1.6
                TGC C 12.6
                TGG W 13.2
                TGT C 10.6
                TTA L 7.7
                TTC F 20.3
                TTG L 12.9
                TTT F 17.6
                """.trimIndent()
            )
        }

        /** Saccharomyces cerevisiae, Kazusa species=4932 (gbpln: 14411 CDS, 6534504 codons). */
        val YEAST: CodonUsage by lazy {
            parse(
                "Saccharomyces cerevisiae", "Kazusa Codon Usage Database, species=4932 (gbpln: 14411 CDS)", 6534504L,
                """
                AAA K 41.9
                AAC N 24.8
                AAG K 30.8
                AAT N 35.7
                ACA T 17.8
                ACC T 12.7
                ACG T 8.0
                ACT T 20.3
                AGA R 21.3
                AGC S 9.8
                AGG R 9.2
                AGT S 14.2
                ATA I 17.8
                ATC I 17.2
                ATG M 20.9
                ATT I 30.1
                CAA Q 27.3
                CAC H 7.8
                CAG Q 12.1
                CAT H 13.6
                CCA P 18.3
                CCC P 6.8
                CCG P 5.3
                CCT P 13.5
                CGA R 3.0
                CGC R 2.6
                CGG R 1.7
                CGT R 6.4
                CTA L 13.4
                CTC L 5.4
                CTG L 10.5
                CTT L 12.3
                GAA E 45.6
                GAC D 20.2
                GAG E 19.2
                GAT D 37.6
                GCA A 16.2
                GCC A 12.6
                GCG A 6.2
                GCT A 21.2
                GGA G 10.9
                GGC G 9.8
                GGG G 6.0
                GGT G 23.9
                GTA V 11.8
                GTC V 11.8
                GTG V 10.8
                GTT V 22.1
                TAA * 1.1
                TAC Y 14.8
                TAG * 0.5
                TAT Y 18.8
                TCA S 18.7
                TCC S 14.2
                TCG S 8.6
                TCT S 23.5
                TGA * 0.7
                TGC C 4.8
                TGG W 10.4
                TGT C 8.1
                TTA L 26.2
                TTC F 18.4
                TTG L 27.2
                TTT F 26.1
                """.trimIndent()
            )
        }

        /** Escherichia coli K-12, Kazusa species=83333 (gbbct: only 14 CDS, 5122 codons). Small sample:
         * the optimizer warns when used. Kept so the discrepancy is visible; prefer a larger table.
         */
        val ECOLI_K12_SMALL_SAMPLE: CodonUsage by lazy {
            parse(
                "Escherichia coli K12", "Kazusa Codon Usage Database, species=83333 (gbbct: 14 CDS)", 5122L,
                """
                AAA K 33.2
                AAC N 24.4
                AAG K 12.1
                AAT N 21.9
                ACA T 6.4
                ACC T 22.8
                ACG T 11.5
                ACT T 8.0
                AGA R 1.4
                AGC S 16.6
                AGG R 1.6
                AGT S 7.2
                ATA I 3.7
                ATC I 18.2
                ATG M 24.8
                ATT I 30.5
                CAA Q 12.1
                CAC H 13.1
                CAG Q 27.7
                CAT H 15.8
                CCA P 6.6
                CCC P 6.4
                CCG P 26.7
                CCT P 8.4
                CGA R 4.3
                CGC R 26.0
                CGG R 4.1
                CGT R 21.1
                CTA L 5.3
                CTC L 10.5
                CTG L 46.9
                CTT L 11.9
                GAA E 43.7
                GAC D 20.5
                GAG E 18.4
                GAT D 37.9
                GCA A 21.1
                GCC A 31.6
                GCG A 38.5
                GCT A 10.7
                GGA G 9.2
                GGC G 33.4
                GGG G 8.6
                GGT G 21.3
                GTA V 11.5
                GTC V 11.7
                GTG V 26.4
                GTT V 16.8
                TAA * 1.8
                TAC Y 14.6
                TAG * 0.0
                TAT Y 16.8
                TCA S 7.8
                TCC S 5.5
                TCG S 8.0
                TCT S 5.7
                TGA * 1.0
                TGC C 8.0
                TGG W 10.7
                TGT C 5.9
                TTA L 15.2
                TTC F 15.0
                TTG L 11.9
                TTT F 19.7
                """.trimIndent()
            )
        }
    }
}
