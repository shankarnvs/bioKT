package biokt.structure

import java.io.File

/** One ATOM record of a PDB file. Coordinates are in angstroms. [tempFactor] is the B-factor column;
 * for AlphaFold models it holds the per-residue pLDDT confidence (0-100).
 */
data class PdbAtom(
    val serial: Int,
    val name: String,
    val altLoc: Char,
    val resName: String,
    val chain: Char,
    val resSeq: Int,
    val iCode: Char,
    val position: Point3D,
    val occupancy: Double,
    val tempFactor: Double,
    val element: String
)

/** Atoms of one residue, keyed by atom name (e.g. "N", "CA", "C", "O", "CB"). */
data class PdbResidue(val chain: Char, val resSeq: Int, val iCode: Char, val resName: String,
                      val atoms: Map<String, PdbAtom>) {
    val id: String get() = "$chain:$resSeq${if (iCode == ' ') "" else iCode.toString()}"
    fun atom(name: String): Point3D? = atoms[name]?.position
}

/** Parsed ATOM records of a PDB file, grouped into residues in file order.
 *
 * Only ATOM records are read (HETATM is ignored). Where a residue has alternate locations, only the first
 * one (blank or 'A') is kept. Column positions follow the PDB format specification.
 */
class PdbStructure private constructor(val residues: List<PdbResidue>) {

    val chains: List<Char> by lazy { residues.map { it.chain }.distinct() }

    /** Residues of one chain, in file order. */
    fun chain(chain: Char): List<PdbResidue> = residues.filter { it.chain == chain }

    /** Backbone N, CA and C positions of a chain, for use with [BackboneGeometry] and [BackboneValidation]. */
    fun backbone(chain: Char): List<BackboneResidue> = chain(chain).map {
        BackboneResidue(it.id, it.atom("N"), it.atom("CA"), it.atom("C"))
    }

    /** C-alpha coordinates of a chain (residues without a CA atom are skipped). */
    fun caCoordinates(chain: Char): List<Point3D> = chain(chain).mapNotNull { it.atom("CA") }

    /** Per-residue confidence: the CA atom's B-factor column (pLDDT for AlphaFold models). Residues without CA are skipped. */
    fun plddt(chain: Char): List<Double> = chain(chain).mapNotNull { it.atoms["CA"]?.tempFactor }

    companion object {
        fun read(file: File): PdbStructure = parse(file.readLines())

        fun parse(lines: Iterable<String>): PdbStructure {
            val groups = LinkedHashMap<String, MutableMap<String, PdbAtom>>()
            val meta = HashMap<String, PdbResidue>()
            for (line in lines) {
                if (!line.startsWith("ATOM")) continue
                require(line.length >= 54) { "Truncated ATOM record: $line" }
                val altLoc = line.getOrElse(16) { ' ' }
                if (altLoc != ' ' && altLoc != 'A') continue
                val name = line.substring(12, 16).trim()
                val resName = line.substring(17, 20).trim()
                val chain = line.getOrElse(21) { ' ' }
                val resSeq = line.substring(22, 26).trim().toInt()
                val iCode = line.getOrElse(26) { ' ' }
                val x = line.substring(30, 38).trim().toDouble()
                val y = line.substring(38, 46).trim().toDouble()
                val z = line.substring(46, 54).trim().toDouble()
                val occupancy = line.substringOrNull(54, 60)?.toDouble() ?: 1.0
                val temp = line.substringOrNull(60, 66)?.toDouble() ?: 0.0
                val element = line.substringOrNull(76, 78) ?: name.take(1)
                val serial = line.substring(6, 11).trim().toInt()
                val atom = PdbAtom(serial, name, altLoc, resName, chain, resSeq, iCode,
                    Point3D(x, y, z), occupancy, temp, element)
                val key = "$chain|$resSeq|$iCode|$resName"
                groups.getOrPut(key) { LinkedHashMap() }.putIfAbsent(name, atom)
                meta.putIfAbsent(key, PdbResidue(chain, resSeq, iCode, resName, emptyMap()))
            }
            val residues = groups.map { (key, atoms) ->
                val m = meta.getValue(key)
                PdbResidue(m.chain, m.resSeq, m.iCode, m.resName, atoms)
            }
            return PdbStructure(residues)
        }

        private fun String.substringOrNull(from: Int, to: Int): String? {
            if (length < to) return null
            return substring(from, to).trim().ifEmpty { null }
        }
    }
}
