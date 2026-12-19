package biokt.mhc

/** MHC class I 9-mer binding scorer for the alleles in `mhc/mhc1-pssm.tsv`.
 *
 * Each allele has a position-specific log-odds matrix trained on IEDB quantitative binding data
 * (binder ≤ 500 nM vs non-binder ≥ 5000 nM, split by PubMed ID; see benchmarks/vaccine/scripts/train_mhc1_pssm.py).
 * [score] returns the sum of position weights. Higher means more likely to bind; the value is a log-odds
 * ratio, not an IC50 or a percentile rank. Accuracy varies by allele: the held-out AUCs are reported in
 * benchmarks/vaccine/results/mhc1_eval.tsv, and some test sets are very small.
 *
 * This is a sequence-only model for 9-mers. It is not NetMHCpan and makes no claim to match its accuracy.
 */
object MhcIPredictor {
    const val PEPTIDE_LENGTH = 9
    private const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
    private const val RESOURCE = "/mhc/mhc1-pssm.tsv"

    private val weights: Map<String, Array<DoubleArray>> by lazy { load() }

    /** Alleles with trained weights, sorted. */
    val alleles: List<String> by lazy { weights.keys.sorted() }

    /** Log-odds score of a 9-residue [peptide] for [allele]. Throws on unknown allele or invalid peptide. */
    fun score(allele: String, peptide: String): Double {
        val matrix = weights[allele] ?: throw IllegalArgumentException("No trained model for allele $allele")
        val seq = peptide.uppercase()
        require(seq.length == PEPTIDE_LENGTH) { "Peptide must be $PEPTIDE_LENGTH residues, got ${seq.length}" }
        require(seq.all { it in AMINO_ACIDS }) { "Peptide contains non-standard residues: $peptide" }
        var total = 0.0
        for (pos in 0 until PEPTIDE_LENGTH) {
            total += matrix[pos][AMINO_ACIDS.indexOf(seq[pos])]
        }
        return total
    }

    private fun load(): Map<String, Array<DoubleArray>> {
        val stream = MhcIPredictor::class.java.getResourceAsStream(RESOURCE)
            ?: throw IllegalStateException("Missing resource $RESOURCE")
        val raw = HashMap<String, Array<DoubleArray>>()
        stream.bufferedReader().useLines { lines ->
            for (line in lines) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("allele\t")) continue
                val f = line.split('\t')
                require(f.size == 4) { "Malformed weights line: $line" }
                val matrix = raw.getOrPut(f[0]) { Array(PEPTIDE_LENGTH) { DoubleArray(AMINO_ACIDS.length) } }
                val pos = f[1].toInt() - 1
                val aaIndex = AMINO_ACIDS.indexOf(f[2][0])
                require(pos in 0 until PEPTIDE_LENGTH && aaIndex >= 0) { "Bad position or residue: $line" }
                matrix[pos][aaIndex] = f[3].toDouble()
            }
        }
        return raw
    }
}
