package biokt.structure.ca3d

import biokt.structure.Esm2Encoder
import biokt.structure.PdbStructure
import biokt.structure.Seq2StructNetwork
import java.io.File
import java.util.Locale

/**
 * Kotlin entry point for the MTBV8 3D images.
 *
 * Modes:
 *   unfolded <fasta> <outDir>   runs the BioKt seq2struct network (ESM-2 8M + CNN-BiLSTM, Kotlin weights),
 *                               builds the coarse C-alpha trace, writes PDB/TSV/report and renders the PNG.
 *   render-pdb <pdb> <outDir>   renders a C-alpha PDB (for example the ESMFold output) coloured by pLDDT.
 *
 * Usage (repository root, after `gradlew --offline -p biokt classes`):
 *   java -cp "biokt/build/classes/kotlin/main;biokt/build/resources/main;<kotlin-stdlib jar>" biokt.structure.ca3d.Structure3dMainKt unfolded <fasta> <outDir>
 */
fun main(args: Array<String>) {
    if (args.firstOrNull() == "validate-esmfold") {
        require(args.size == 4) { "usage: validate-esmfold <pdb> <outTsv> <pythonSummaryTsv>" }
        EsmfoldValidation.run(File(args[1]), File(args[2]), File(args[3]))
        return
    }
    require(args.size == 3) { "usage: unfolded <fasta> <outDir> | render-pdb <pdb> <outDir> | validate-esmfold <pdb> <outTsv> <summaryTsv>" }
    when (args[0]) {
        "unfolded" -> unfolded(File(args[1]), File(args[2]))
        "render-pdb" -> renderPdb(File(args[1]), File(args[2]))
        else -> error("unknown mode ${args[0]}")
    }
}

private fun unfolded(fasta: File, outDir: File) {
    val sequence = fasta.readLines().filter { !it.startsWith(">") }.joinToString("") { it.trim().uppercase(Locale.ROOT) }
    println("sequence length ${sequence.length}")

    val encoder = Esm2Encoder.load()
    val network = Seq2StructNetwork.load()
    val out = network.predict(sequence, encoder)
    val ss = out.secondaryStructure()
    // probabilities rows are [coil, helix, strand]
    val p = out.probabilities
    val helix = DoubleArray(sequence.length) { p[it][1].toDouble() }
    val strand = DoubleArray(sequence.length) { p[it][2].toDouble() }
    val cn = DoubleArray(sequence.length) { out.contactNumber[it].toDouble() }

    outDir.mkdirs()
    File(outDir, "construct_seq2struct_kt.tsv").printWriter().use { w ->
        w.println("residue\taa\tss\tp_coil\tp_helix\tp_strand\tpred_cn")
        for (i in sequence.indices) {
            w.println(String.format(Locale.ROOT, "%d\t%c\t%c\t%.4f\t%.4f\t%.4f\t%.3f",
                i + 1, sequence[i], ss[i], p[i][0], p[i][1], p[i][2], cn[i]))
        }
    }
    println("predicted secondary structure: H=${ss.count { it == 'H' }} E=${ss.count { it == 'E' }} C=${ss.count { it == 'C' }}")

    val builder = CaTraceBuilder(helix, strand, cn)
    val result = builder.build()
    println("selected seed ${result.seed}, final loss ${String.format(Locale.ROOT, "%.2f", result.loss)}")

    writeCaPdb(File(outDir, "construct_ca_model_kt.pdb"), sequence, result.coords)
    StructureRender.render(
        result.coords,
        Array(sequence.length - 1) { i -> StructureRender.SS_COLOURS[ss[i]]!! },
        "MTBV8 construct: coarse Cα model (933 residues), predicted secondary structure",
        StructureRender.SS_LEGEND,
        File(outDir, "construct_ca_model_kt.png"),
    )
    println("wrote ${File(outDir, "construct_ca_model_kt.png").path}")
}

private fun renderPdb(pdb: File, outDir: File) {
    val structure = PdbStructure.read(pdb)
    val residues = structure.chain(structure.chains.first())
    val ca = residues.filter { it.atom("CA") != null }
    val coords = DoubleArray(3 * ca.size)
    val plddt = DoubleArray(ca.size)
    ca.forEachIndexed { i, r ->
        val pt = r.atom("CA")!!
        coords[3 * i] = pt.x; coords[3 * i + 1] = pt.y; coords[3 * i + 2] = pt.z
        plddt[i] = r.atoms["CA"]!!.tempFactor
    }
    val mean = plddt.average()
    println("residues ${ca.size}, mean pLDDT ${String.format(Locale.ROOT, "%.2f", mean)}")
    outDir.mkdirs()
    StructureRender.render(
        coords,
        Array(ca.size - 1) { StructureRender.plddtColour(plddt[it]) },
        "MTBV8 construct: ESMFold model (933 residues), coloured by pLDDT",
        StructureRender.PLDDT_LEGEND,
        File(outDir, "construct_esmfold_plddt_kt.png"),
    )
    println("wrote ${File(outDir, "construct_esmfold_plddt_kt.png").path}")
}

private fun writeCaPdb(file: File, sequence: String, coords: DoubleArray) {
    val three = mapOf('A' to "ALA", 'R' to "ARG", 'N' to "ASN", 'D' to "ASP", 'C' to "CYS", 'Q' to "GLN", 'E' to "GLU",
        'G' to "GLY", 'H' to "HIS", 'I' to "ILE", 'L' to "LEU", 'K' to "LYS", 'M' to "MET", 'F' to "PHE", 'P' to "PRO",
        'S' to "SER", 'T' to "THR", 'W' to "TRP", 'Y' to "TYR", 'V' to "VAL")
    file.printWriter().use { w ->
        w.println("REMARK  BioKt Kotlin coarse C-alpha model of MTBV8 (not an atomic structure)")
        for (i in sequence.indices) {
            w.println(String.format(Locale.ROOT,
                "ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           C",
                i + 1, three[sequence[i]] ?: "UNK", i + 1, coords[3 * i], coords[3 * i + 1], coords[3 * i + 2], 1.0, 0.0))
        }
        w.println("END")
    }
}
