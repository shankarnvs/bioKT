# ESMFold weights: manual download procedure

The ESMFold model weights are about 8.5 GB and are **not tracked by git**. They are never committed.
Anyone who needs them (including a future user of this repository) must download them manually,
using the steps below. Nothing in the build scripts downloads them automatically.

## Where the files go

Git-ignored folder (ignored by `benchmarks/vaccine/.gitignore`, rule `data/structures/`):

    benchmarks/vaccine/data/structures/derived/esmfold/

Windows path: `<repo>\benchmarks\vaccine\data\structures\derived\esmfold\`
WSL path:     `/mnt/c/<path-to-repo>/benchmarks/vaccine/data/structures/derived/esmfold/`

Replace `<repo>` and `<path-to-repo>` with the location where you cloned this repository.

## Files and sizes (from server Content-Length, checked 2026-12-04)

| File | Size (bytes) | Size |
|---|---|---|
| `esmfold_3B_v1.pt` (ESMFold folding weights) | 2,771,653,574 | 2.77 GB |
| `esm2_t36_3B_UR50D.pt` (ESM-2 3B language model) | 5,678,116,398 | 5.68 GB |
| `esm2_t36_3B_UR50D-contact-regression.pt` (contact head) | 6,759 | 6.8 KB |
| **Total** | **8,449,776,731** | **about 8.45 GB** |

Free disk space needed: at least 9 GB.

## Steps (run in WSL, Ubuntu shell)

1. Create the target folder:

```bash
mkdir -p "/mnt/c/<path-to-repo>/benchmarks/vaccine/data/structures/derived/esmfold"
cd "/mnt/c/<path-to-repo>/benchmarks/vaccine/data/structures/derived/esmfold"
```

2. Download the three files. `-c` resumes an interrupted download, so run the same commands again if the connection drops:

```bash
wget -c https://dl.fbaipublicfiles.com/fair-esm/models/esmfold_3B_v1.pt
wget -c https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t36_3B_UR50D.pt
wget -c https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t36_3B_UR50D-contact-regression.pt
```

3. Check the sizes against the table above:

```bash
ls -l *.pt
```

   Each size must match the table exactly. If one is smaller, run its `wget -c` command again.

4. Copy the files to the PyTorch cache folder, which the `fair-esm` loader reads. WSL is used only for downloading, so this step writes to the Windows profile (`%USERPROFILE%\.cache\torch`):

```bash
mkdir -p "/mnt/c/Users/<your-user>/.cache/torch/hub/checkpoints"
cp *.pt "/mnt/c/Users/<your-user>/.cache/torch/hub/checkpoints/"
```

   The loader looks for the weights in this cache folder by file name. Leave the originals in `derived/esmfold/` too. This copy takes another 8.45 GB of disk space on C:.

## Notes

- Keep the files out of git. Do not `git add` anything under `benchmarks/vaccine/data/structures/`.
- The downloaded files are third-party model weights from Meta AI (fair-esm). Check the upstream license before redistributing them.
- The Windows-side OpenFold dependency is not covered by this procedure. Running ESMFold itself needs a separate setup step, which is not yet written.
- Upstream file names and sizes can change. If a size differs from the table, do not assume the download is correct. Check the upstream `fair-esm` release before using the files.
