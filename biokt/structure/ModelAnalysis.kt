package biokt.structure

import biokt.dynamics.ElasticNetwork
import java.io.File

/** pLDDT summary of one chain. Thresholds follow AlphaFold's convention: 70 (confident) and 90 (very high). */
data class PlddtSummary(val residues: Int, val mean: Double, val fractionAtLeast70: Double, val fractionAtLeast90: Double)

/** Elastic-network analysis of one chain's C-alpha trace.
 * [msf] is the per-residue relative mean-square fluctuation, normalized to mean one (see [ElasticNetwork]).
 * [slowestEigenvalue] is the softest non-rigid mode's eigenvalue; NaN when the network has no such mode.
 */
data class ChainAnalysis(val chain: Char, val residueIds: List<String>, val plddt: List<Double>,
                         val msf: List<Double>, val contacts: Int, val zeroModes: Int, val slowestEigenvalue: Double)

object ModelAnalysis {

    fun plddtSummary(values: List<Double>): PlddtSummary {
        require(values.isNotEmpty()) { "No pLDDT values" }
        return PlddtSummary(values.size, values.average(),
            values.count { it >= 70.0 }.toDouble() / values.size,
            values.count { it >= 90.0 }.toDouble() / values.size)
    }

    /** Analyze one chain. Residues without a CA atom are skipped, as in [PdbStructure.caCoordinates]. */
    fun analyzeChain(structure: PdbStructure, chain: Char, cutoff: Double = 15.0): ChainAnalysis {
        val residues = structure.chain(chain).filter { it.atom("CA") != null }
        require(residues.size >= 3) { "Chain $chain has ${residues.size} CA atoms; need at least 3" }
        val sites = residues.map { it.atom("CA")!! }
        val network = ElasticNetwork.analyze(sites, cutoff)
        return ChainAnalysis(
            chain = chain,
            residueIds = residues.map { it.id },
            plddt = residues.map { it.atoms.getValue("CA").tempFactor },
            msf = network.relativeMeanSquareFluctuation,
            contacts = network.contacts,
            zeroModes = network.zeroModes,
            slowestEigenvalue = network.modes.firstOrNull()?.eigenvalue ?: Double.NaN
        )
    }
}

/** Command-line runner: analyzes every PDB file in a folder and writes per-model and per-residue TSV files.
 * Usage: ModelAnalysisKt <folder> <output folder> [cutoff in angstroms, default 15]
 */
fun main(args: Array<String>) {
    require(args.size >= 2) { "Usage: ModelAnalysisKt <pdb folder> <output folder> [cutoff]" }
    val input = File(args[0])
    val output = File(args[1]).apply { mkdirs() }
    val cutoff = args.getOrNull(2)?.toDouble() ?: 15.0
    val files = input.listFiles { f -> f.name.endsWith(".pdb") }?.sortedBy { it.name }.orEmpty()
    require(files.isNotEmpty()) { "No .pdb files in ${input.path}" }

    val summary = StringBuilder("model\tchain\tresidues\tmean_plddt\tfrac_plddt_ge70\tfrac_plddt_ge90\tcontacts\tzero_modes\tslowest_eigenvalue\n")
    for (file in files) {
        val structure = PdbStructure.read(file)
        for (chain in structure.chains) {
            if (structure.caCoordinates(chain).size < 3) continue
            val result = ModelAnalysis.analyzeChain(structure, chain, cutoff)
            val p = ModelAnalysis.plddtSummary(result.plddt)
            summary.append("${file.nameWithoutExtension}\t$chain\t${p.residues}\t${"%.2f".format(p.mean)}\t" +
                "${"%.3f".format(p.fractionAtLeast70)}\t${"%.3f".format(p.fractionAtLeast90)}\t" +
                "${result.contacts}\t${result.zeroModes}\t${"%.6g".format(result.slowestEigenvalue)}\n")
            File(output, "${file.nameWithoutExtension}_chain${chain}_residues.tsv").writeText(buildString {
                append("residue\tplddt\trelative_msf\n")
                result.residueIds.indices.forEach { i ->
                    append("${result.residueIds[i]}\t${result.plddt[i]}\t${"%.6g".format(result.msf[i])}\n")
                }
            })
        }
    }
    File(output, "summary.tsv").writeText(summary.toString())
    print(summary)
}
