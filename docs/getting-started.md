# Getting started

Written for: a student building BioKt for the first time on Windows, macOS or Linux.

## 1. Requirements

| Tool | Version used | Needed for |
|---|---|---|
| JDK | 17 (the build uses a Java 17 toolchain) | Everything in Kotlin |
| Gradle | not installed separately; the wrapper downloads **Gradle 9.7.1** | Build and tests |
| Kotlin | 1.9.22 (set in `biokt/build.gradle.kts`) | Build |
| Python | 3.10 for the ESMFold and PyTorch tooling; 3.11+ for the simpler scripts | Training and benchmark scripts |
| Git | any recent version | Cloning |

The Kotlin library itself has **no runtime dependencies** beyond the Kotlin standard library. Test and benchmark
code uses JUnit 5 and, for the JMH benchmarks, JMH 1.37. These are fetched by Gradle.

Python packages are listed in [requirements.txt](../requirements.txt). Not every script needs every package.
Each script's header states what it needs.

**Clarification: datasets and trained models.** The repository does not contain third-party datasets or the large
trained models. The ESM-based predictors and the sequence-to-structure network need weight files that you build
yourself. The promoter, MHC, antigenicity and secondary-structure predictors run from the small parameter files that
are included. To rebuild a model, follow [ML model history §4](ml-model-history.md#4-how-to-rebuild-each-model).

## 2. Clone and build

```bash
git clone https://github.com/shankarnvs/bioKt.git
cd bioKT/biokt
```

Linux and macOS:
```bash
sh ./gradlew test installDist
sh ./build/install/biokt/bin/biokt          # runs the demo
```

Windows (PowerShell or cmd):
```powershell
gradlew.bat test installDist
build\install\biokt\bin\biokt.bat
```

The first build downloads Gradle 9.7.1 and the Maven dependencies, so it needs internet access, and it took
about 8 minutes on the machine used to check this release. Later builds can run offline with `--offline`.

Verified on the public release: `gradlew test` reports 152 tests, 0 failures, and 7 skipped. The 7 skipped tests
are the ESM-2 and seq2struct tests in `Esm2Seq2StructTest`. They need weight files that are not in the
repository, so they skip with a message instead of failing. `installDist` followed by the demo reports
`39 passed, 0 failed`.

Outputs:
- `build/libs/biokt-2.0.0.jar`: the library JAR.
- `build/install/biokt/`: a runnable distribution with its dependencies in `lib/`.

## 3. Run the tests

```bash
sh ./gradlew test
```

Results are written to `build/reports/tests/test/index.html`. The suite covers sequences, alignment, I/O,
descriptors, parity with Biopython and with the Python reference implementations, rice annotation, and the
structure and modelling code.

Some tests read parity fixtures from `src/test/resources/`. Those fixtures are small and are included. The
larger reference data that some benchmark scripts use is not included; see
[Data, weights and external resources](data-and-weights.md). If a test needs such data it will say so in its
failure message.

The demo also runs a set of standalone checks and exits with an error if any fails:
```
# Results: 39 passed, 0 failed out of 39 tests
```

## 4. Use BioKt in your own project

Option A, depend on the built JAR. Copy `build/libs/biokt-2.0.0.jar` into your project's `libs/` folder and add:

```kotlin
dependencies {
    implementation(files("libs/biokt-2.0.0.jar"))
}
```

Option B, copy the sources. For Android or a custom build, copy the production Kotlin files you need. Copy the
resources they load (see the resource table in [Architecture](architecture.md#resources-loaded-at-runtime)).

A first program:

```kotlin
import biokt.*

fun main() {
    val gene = DNASequence("ATGGCCATTGTAATGGGCCGCTGA")
    val protein = gene.translate()          // ProteinSequence
    println(protein)
    println(ProteinAnalysis(protein).molecularWeight())   // Da, average mass
}
```

The API has grown over several revisions. Check the exact names in `BioKt_v2_API_Docs.html` or the source
(`biokt/Sequence.kt`, `biokt/ProteinAnalysis.kt`) before you rely on them in a paper.

## 5. Run the benchmark drivers

Each benchmark has its own README. Start with the simplest:

| Benchmark | README | Needs external data? |
|---|---|---|
| Machine learning (Iris parity, membrane panel) | [benchmarks/ml](../benchmarks/ml/README.md) | UniProt exports you download |
| JVM performance (JMH) | [benchmarks/performance](../benchmarks/performance/README.md) | Rice test data you download |
| Rice annotation correctness | [benchmarks/rice-annotation](../benchmarks/rice-annotation/README.md) | Fixtures in the folder |
| MTBV8 vaccine | [benchmarks/vaccine](../benchmarks/vaccine/README.md) | Yes, several large datasets (see [data guide](data-and-weights.md)) |

## 6. Python environment (only for the training scripts)

```bash
python -m venv .venv
. .venv/bin/activate                        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

ESMFold needs extra steps and a specific Python version. Follow
[benchmarks/vaccine/structure3d/REBUILD.md](../benchmarks/vaccine/structure3d/REBUILD.md) for that.

## 7. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `Unsupported class file major version` | Gradle is running on a JDK other than 17. Set `JAVA_HOME` to a JDK 17 install. |
| Build fails with "daemon disappeared" on Windows | Run `gradlew --stop`, then retry with `--no-daemon`. Increase memory in `~/.gradle/gradle.properties` with `org.gradle.jvmargs=-Xmx2g`. |
| A predictor throws because `getResourceAsStream` returned null | The packaged resource is missing. Run `gradlew classes` and check that the file is under `build/resources/main/`. The resource table is in [Architecture](architecture.md#resources-loaded-at-runtime). |
| The ESM or seq2struct predictor cannot find `structure/weights/*.bin` | Those large weight files are not in the repository. See [data guide](data-and-weights.md#model-weights-not-in-the-repository). |
| A Python script says `Set KOTLIN_STDLIB_JAR` | Set the variable to the path of `kotlin-stdlib-1.9.22.jar` in your Gradle cache (`~/.gradle/caches/modules-2/files-2.1/org.jetbrains.kotlin/kotlin-stdlib/`). The vaccine allergenicity driver needs it. |
