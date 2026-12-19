package biokt.mhc

/** MHC class II (HLA-DRB1) binding scorer, built from 9-mer PSSMs in `mhc/mhc2-pssm.tsv`.
 *
 * Trained by benchmarks/vaccine/scripts/train_mhc2_pssm.py on IEDB quantitative binding data. Each
 * peptide is scored by its best 9-mer window, so peptides of any length from 9 residues upward are accepted.
 * Class II binding cores are not labelled in IEDB records, so training uses every window of a labelled
 * peptide. That is a known simplification. Held-out AUCs are in benchmarks/vaccine/results/mhc2_eval.tsv.
 *
 * The score is a log-odds sum, not an IC50 or a percentile rank. This is a sequence-only model. It is not
 * NetMHCIIpan and makes no claim to match its accuracy.
 */
object MhcIIPredictor {
    const val WINDOW = 9
    private const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
    private const val RESOURCE = "/mhc/mhc2-pssm.tsv"

    private val weights: Map<String, Array<DoubleArray>> by lazy { load() }

    /** Alleles with trained weights, sorted. */
    val alleles: List<String> by lazy { weights.keys.sorted() }

    /** Best 9-mer log-odds score of [peptide] for [allele]. Throws on unknown allele or invalid peptide. */
    fun score(allele: String, peptide: String): Double {
        val matrix = weights[allele] ?: throw IllegalArgumentException("No trained model for allele $allele")
        val seq = peptide.uppercase()
        require(seq.length >= WINDOW) { "Peptide must be at least $WINDOW residues, got ${seq.length}" }
        require(seq.all { it in AMINO_ACIDS }) { "Peptide contains non-standard residues: $peptide" }
        var best = Double.NEGATIVE_INFINITY
        for (start in 0..seq.length - WINDOW) {
            var total = 0.0
            for (pos in 0 until WINDOW) {
                total += matrix[pos][AMINO_ACIDS.indexOf(seq[start + pos])]
            }
            if (total > best) best = total
        }
        return best
    }

    private fun load(): Map<String, Array<DoubleArray>> {
        val stream = MhcIIPredictor::class.java.getResourceAsStream(RESOURCE)
            ?: throw IllegalStateException("Missing resource $RESOURCE")
        val raw = HashMap<String, Array<DoubleArray>>()
        stream.bufferedReader().useLines { lines ->
            for (line in lines) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("allele\t")) continue
                val f = line.split('\t')
                require(f.size == 4) { "Malformed weights line: $line" }
                val matrix = raw.getOrPut(f[0]) { Array(WINDOW) { DoubleArray(AMINO_ACIDS.length) } }
                val pos = f[1].toInt() - 1
                val aaIndex = AMINO_ACIDS.indexOf(f[2][0])
                require(pos in 0 until WINDOW && aaIndex >= 0) { "Bad position or residue: $line" }
                matrix[pos][aaIndex] = f[3].toDouble()
            }
        }
        return raw
    }
}
