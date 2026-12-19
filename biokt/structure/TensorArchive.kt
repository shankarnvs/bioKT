package biokt.structure

import java.nio.ByteBuffer
import java.nio.ByteOrder

/** A float32 tensor stored row-major, with its PyTorch shape. */
class Tensor(val shape: IntArray, val data: FloatArray)

/** Named tensors read from the BKTW binary written by benchmarks/vaccine/scripts/export_esm_to_biokt.py.
 *
 * Format (little-endian): magic "BKTW", version int32 (1), tensor count int32; then per tensor a name
 * (length-prefixed UTF-8), the rank and dimensions as int32, and the float32 values.
 */
class TensorArchive private constructor(private val tensors: Map<String, Tensor>) {
    operator fun get(name: String): Tensor =
        tensors[name] ?: throw IllegalArgumentException("Missing tensor $name")

    val names: Set<String> get() = tensors.keys

    companion object {
        private const val MAGIC = "BKTW"
        private const val VERSION = 1

        fun resource(path: String): TensorArchive {
            val stream = TensorArchive::class.java.getResourceAsStream(path)
                ?: throw IllegalStateException("Missing resource $path")
            return fromBytes(stream.use { it.readBytes() })
        }

        fun fromBytes(bytes: ByteArray): TensorArchive {
            require(bytes.size >= 12 && String(bytes, 0, 4, Charsets.US_ASCII) == MAGIC) { "Not a $MAGIC archive" }
            val buf = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN)
            buf.position(4)
            val version = buf.int
            require(version == VERSION) { "Unsupported archive version $version" }
            val count = buf.int
            val tensors = LinkedHashMap<String, Tensor>(count)
            repeat(count) {
                val nameBytes = ByteArray(buf.int).also { buf.get(it) }
                val name = String(nameBytes, Charsets.UTF_8)
                val shape = IntArray(buf.int) { buf.int }
                val size = shape.fold(1) { acc, d -> acc * d }
                tensors[name] = Tensor(shape, FloatArray(size) { buf.float })
            }
            require(!buf.hasRemaining()) { "Trailing bytes after the last tensor" }
            return TensorArchive(tensors)
        }
    }
}
