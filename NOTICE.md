# Reference data

## FamilyTreeDNA

The default marker index uses branch names, ancestry and variant facts from the [public FamilyTreeDNA Y haplotree](https://www.familytreedna.com/public/y-dna-haplotree), release 8704, published 18 December 2026. Source credit goes to FamilyTreeDNA.com. CladeRunner filters ambiguous markers and positions. The index contains no kit records, frequencies, geographic summaries or sample assignments.

The [index builder](tools/ftdna.py) takes the [source tree](https://www.familytreedna.com/public/y-dna-haplotree/get) and the [UCSC hg38 to hg19 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/). Only unique forward-strand matches on Y are retained. The source endpoint changes. The builder checks the release and the chain digest. The chain itself is not included. See the [UCSC terms](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/README.txt) and [FamilyTreeDNA policy](https://www.familytreedna.com/legal/copyright-policy) before reusing source material. No license to third-party material is granted by CladeRunner.

```sh
.venv/bin/python -m pip install pyliftover==0.4.1
.venv/bin/python tools/ftdna.py haplotree.json hg38ToHg19.over.chain.gz
```

## YFull

**YFull tree and marker names.** YFull Team, [YTree 14.08.0](https://github.com/YFullTeam/YTree/tree/3b60781f9b77f4f020b34edefe739260a4ed5d54), [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The builder flattens the tree, omits empty placeholder tips, normalizes aliases and removes ambiguous and recurrent marker groups.

**Native coordinates and alleles.** [Yleaf](https://github.com/genid/Yleaf/tree/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523), [GNU GPL version 3](docs/GPL-3.txt). The builder joins each build separately by alias, restricts the position range, excludes conflicts and stores a compact index. The YFull source tables are [hg19](https://github.com/genid/Yleaf/blob/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523/yleaf/data/hg19/new_positions.txt) and [hg38](https://github.com/genid/Yleaf/blob/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523/yleaf/data/hg38/new_positions.txt).

The [YFull panel builder](tools/reference.py) lists the exact source revisions and SHA-256 digests. Run `python3 tools/reference.py --fetch` to rebuild it. The adapted YFull panel is distributed under GPL v3 with the YFull attribution above.

## Shared catalogue

Before running `python3 tools/pack.py`, place two single-contig Y FASTA files under `.cache`. These [pathPhynder reference sequences](https://github.com/ruidlpm/pathPhynder/tree/bd775a7ecbaddc1c7880463d176cb487b586b3bd/data/reference_sequences) are used only during the build. The builder checks the SHA-256 digest of each uppercase sequence.

```sh
mkdir -p .cache
reference=https://raw.githubusercontent.com/ruidlpm/pathPhynder/bd775a7ecbaddc1c7880463d176cb487b586b3bd/data/reference_sequences
curl -fsSL "$reference/hs37d5_Y.fa" | gzip -c > .cache/chrY.37.fa.gz
curl -fsSL "$reference/GRCH38.p12_Y.fa.gz" -o .cache/chrY.38.fa.gz
```

The [shared catalogue](tools/catalogue.py) checks for reciprocal SNP matches between the two native panels. With these snapshots, FamilyTreeDNA contributes 174,577 additional GRCh37 positions and 178,048 GRCh38 positions to the YFull index. No positions were added to the FamilyTreeDNA index. The build writes each addition, its recipient, assembly, alleles and donor marker to `.cache/shared.tsv.gz`. The two trees keep separate node and marker identifiers.

CladeRunner is independent of the reference providers.
