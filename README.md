# CladeRunner · Beta 2

[Open CladeRunner](https://fj-blanco.github.io/claderunner/) · [Download the offline page](https://github.com/fj-blanco/claderunner/releases/download/v1.0.0-beta.2/CladeRunner.html) · [Read the method](METHOD.md)

CladeRunner traces a paternal line through the Y chromosome tree. The first screen shows a synthetic example on the FamilyTreeDNA tree. You can also select YFull. Drop a file onto **Open a file**, or paste signed SNPs and press **Predict** (Ctrl or Cmd + Enter). Switching trees clears the result and keeps pasted markers so you can run them again.

Beta 2 uses model H. The original score and a second score that accounts for gaps in the tested branches must both support the prediction. With sparse evidence, the result may move to an ancestor or remain unresolved. Include upstream markers when you paste a short SNP list.

For ancient DNA, use the [local BAM reader](#bam) to account for damage near fragment ends. The browser uses those corrected scores when you open its JSON report. Genotype files alone cannot recover the positions of bases within fragments.

Try this in **Paste SNPs**.

```text
M269+ L23+ L51+ L11+ L151+ P312+ DF27+ U106- L21- Z195?
```

The file panel shows the file name and the number of matched SNPs once the analysis finishes. Use **Replace file** for another sample or **Remove** to clear the result.

The diagram shows a selection of nearby branches. Blue lines follow the prediction. Dotted lines skip intermediate branches. Select **Stable ancestor** to inspect the branch that still has support when you set any one SNP score to zero. **Back to prediction** returns to the original call. Exploring a branch leaves the prediction unchanged.

A blue **+** supports the derived allele. A red **−** supports the ancestral allele. An amber **?** marks evidence the caller set aside. A missing SNP has no vote. Select a SNP to see its branch, alleles and coordinate source when available. The SNP path starts at the selected branch and runs back toward the root. The three counters filter the list. **Save TSV** exports all matched markers.

A **Stable call** passes every single-SNP check. When there is no stable branch, the prediction is shown on its own. More coverage or a different reference tree can change either result.

## Files

- **VCF** · One sample, biallelic SNPs on Y, chrY or 24. Plain text, gzip and standard BGZF. Select GRCh37 or GRCh38 before opening. If the file omits a reference length, check the build yourself.
- **Raw genotypes** · A forward-strand table with marker ID, chromosome, position and genotype. The two alleles may be separate columns. Use the same build as the file.
- **Signed markers** · Separate names with spaces, commas or newlines. Aliases count once.
- **BAM** · Use the local reader below, then open its JSON report in the browser.

Files are processed locally. The hosted page downloads its reference when it opens. The offline HTML includes it. Neither version sends your DNA to a server. Reports and exports contain genetic information. Keep them out of public issues and repositories.

## BAM

For one individual in a coordinate-sorted, indexed GRCh37 BAM, run these commands from the source directory with Python 3.11 or newer. Keep the BAM and index together.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python claderunner.py /path/to/sample.bam > report.json
```

Open `report.json` in CladeRunner with the same tree selected. The default is FamilyTreeDNA. For YFull, add `--tree yfull` to the command. The reader uses base and mapping qualities, groups overlapping observations by fragment coordinates and estimates residual C→T and G→A noise when it finds suitable controls. It assumes a double-stranded ancient DNA library. A VCF lacks the fragment ends needed for this step.

With `--reserve`, the reader uses about one fifth of the families to fit and predict, then checks the last branch with the rest. Leave it off for a full-data call. Large samples can exceed the reader’s memory limit.

## Engine

The [Rust engine](src/lib.rs) runs in WebAssembly. It scores the tree and checks how far the call survives removing one marker. The [browser reader](docs/worker.js) parses local files and computes site evidence. The [Python reader](claderunner.py) handles BAM, fits the molecular error model and runs the same WebAssembly module through Wasmtime. The resulting JSON report also opens in the browser. The [method](METHOD.md) explains the assumptions.

## Run locally

```sh
.venv/bin/python -m unittest discover -s tests
python3 tools/offline.py CladeRunner.html
python3 -m http.server 8000 --bind 127.0.0.1 --directory docs
```

Open [the local page](http://127.0.0.1:8000/). Run `node tests/reader.mjs` with Node 22 or newer to check the web reader. Both panels are ready to use. To regenerate the panels, see [data sources and build instructions](NOTICE.md).

## Build the module

Both reference indexes are compressed inside the WebAssembly module. The Python reader uses those same indexes. The [offline builder](tools/offline.py) embeds the module, reader and interface in one HTML file.

To rebuild the module, first prepare the two native panels and chromosome Y sequences under `.cache` as described in [NOTICE.md](NOTICE.md). With Rust installed, run

```sh
rustup target add wasm32-unknown-unknown
cargo test --locked
python3 tools/pack.py
python3 tools/offline.py CladeRunner.html
```

With Node 22 or newer and the Python environment above, `.venv/bin/python tests/parity.py` compares the browser and desktop paths on simulated inputs for both references.

## Reference

The default is the FamilyTreeDNA public Y tree, release **8704** from 18 December 2026. You can switch to YFull YTree 14.08.0. Each analysis uses a single tree. The same branch may have different names across trees.

| Reference | Nodes including root | GRCh37 positions | GRCh38 positions |
| --- | ---: | ---: | ---: |
| FamilyTreeDNA 8704 | 112,881 | 788,330 | 813,260 |
| YFull 14.08.0 | 44,271 | 347,178 | 352,223 |

The trees share SNP coordinates. The selected tree still determines which branch gets each observation. For example, a SNP can have a name in YFull and a position in FamilyTreeDNA. When the [catalogue checks](METHOD.md#shared-snp-coordinates) pass, CladeRunner can read that SNP from a VCF on either tree. Hover over the SNP or look at `coordinate_source` in the TSV to see where the position came from.

Beta 1 JSON reports reopen under the new model. A reserve check is shown only when the original and new predictions name the same branch. Saved BAM reports keep their original marker IDs and observations. To include newly mapped positions, run the BAM reader again with the updated module.

Both trees are bundled. CladeRunner never queries a DNA provider while you work. A branch may have a name and no mapped positions. These are fixed snapshots. A provider’s current tree may differ.

Beta 2 is experimental. Please use synthetic examples when reporting a problem.
