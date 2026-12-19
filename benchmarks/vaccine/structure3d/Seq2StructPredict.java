// Runs the BioKt sequence-to-structure head (ESM-2 t6 8M + CNN-BiLSTM) on a FASTA file and writes per-residue
// predictions: secondary-structure probabilities (coil, helix, strand) and predicted contact number.
//
// Usage (repository root, after the Kotlin classes are compiled):
//   java -cp "biokt/build/classes/kotlin/main;biokt/build/resources/main;<kotlin-stdlib.jar>" \
//        benchmarks/vaccine/structure3d/Seq2StructPredict.java <input.fasta> <output.tsv>

import biokt.structure.Esm2Encoder;
import biokt.structure.Seq2StructNetwork;
import biokt.structure.Seq2StructOutput;

import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

public class Seq2StructPredict {
    public static void main(String[] args) throws Exception {
        if (args.length != 2) {
            System.err.println("usage: Seq2StructPredict <input.fasta> <output.tsv>");
            System.exit(2);
        }
        String sequence = readFastaSequence(Path.of(args[0]));
        System.err.println("sequence length: " + sequence.length());

        Esm2Encoder encoder = Esm2Encoder.Companion.load();
        Seq2StructNetwork network = Seq2StructNetwork.Companion.load();
        Seq2StructOutput out = network.predict(sequence, encoder);

        String ss = out.secondaryStructure();
        try (PrintWriter w = new PrintWriter(Files.newBufferedWriter(Path.of(args[1]), StandardCharsets.UTF_8))) {
            w.println("residue\taa\tss\tp_coil\tp_helix\tp_strand\tpred_cn");
            for (int i = 0; i < sequence.length(); i++) {
                float[] p = out.getProbabilities()[i];
                w.println(String.format(Locale.ROOT, "%d\t%c\t%c\t%.4f\t%.4f\t%.4f\t%.3f",
                        i + 1, sequence.charAt(i), ss.charAt(i), p[0], p[1], p[2], out.getContactNumber()[i]));
            }
        }
        System.err.println("wrote " + args[1]);
    }

    private static String readFastaSequence(Path path) throws Exception {
        List<String> lines = Files.readAllLines(path, StandardCharsets.UTF_8);
        StringBuilder sb = new StringBuilder();
        for (String line : lines) {
            if (line.startsWith(">")) continue;
            sb.append(line.trim().toUpperCase(Locale.ROOT));
        }
        return sb.toString();
    }
}
