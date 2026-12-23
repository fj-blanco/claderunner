# How CladeRunner chooses a branch

Imagine a sample with strong support for a branch and only one positive SNP on its child. A single error could move the call back to the parent. CladeRunner reports both the deepest supported placement and the deepest branch that survives removing any one SNP.

## Shared SNP coordinates

A branch belongs to one tree. A genomic position can be useful on both. The [catalogue builder](tools/catalogue.py) matches markers before the browser or desktop reader sees a sample. It has no access to branch assignments, sample calls or evaluation labels.

1. Look for an exact SNP name or synonym after the source builders have normalized names and removed recurring groups. Both groups must resolve uniquely to each other.
2. Reject a pair if either name had a rejected mapping, the ancestral and derived alleles disagree, or both panels give different positions for the same assembly.
3. Fill only a missing position on the same assembly. Keep occupied and previously rejected positions unavailable. Check that the chromosome Y reference base is one of the two alleles.
4. Keep each tree’s existing marker ID, branch and parent. A borrowed coordinate can never become a donor. One position can contribute at most one observation to the selected tree.

The module records the source separately for each assembly. All native positions are retained. The catalogue does not merge branch names or assume that two branches with a common marker are equivalent.

## One score per site

For a biallelic marker $j$, let $A_j$ be the ancestral allele, $D_j$ the derived allele and $O_j$ the observations. The raw score is

$$
\ell_j = \log \frac{P(O_j \mid D_j)}{P(O_j \mid A_j)}.
$$

Before adding a site to the tree, mix in a fixed probability $\epsilon=0.001$ of reversed polarity. The score becomes

$$
x_j=\log\frac{(1-\epsilon)e^{\ell_j}+\epsilon}
                   {\epsilon e^{\ell_j}+1-\epsilon}.
$$

This caps the contribution of any one site at $\pm\log(999)$, even at very high depth. The cap applies once per position. Unobserved and excluded sites contribute zero.

### Signed markers and genotypes

A signed call or a consistent raw genotype starts with odds of 99 to 1 in the observed direction. The interface merges matching aliases and masks conflicting ones. For genomic files it masks duplicate mapped positions. A single sign cannot represent depth, strand balance or damage.

For a VCF the genotype must be haploid or homozygous and match the two mapped alleles. CladeRunner compares the two pure genotypes using PL or GL when available. It rejects a conflict with GT. Otherwise it uses allele depths if present. With ancestral and derived depths $a,d$, the working score is

$$
\ell_j=\sum_{i=0}^3 \log \frac{d+4/98+i}{a+4/98+i}
$$

clipped to $[-6,6]$. This is a symmetric beta-binomial likelihood ratio with the two shape parameters $4/98$ and $4+4/98$ interchanged between hypotheses. A minor fraction above 20%, zero depth or a majority against GT excludes the site. GT alone uses the signed-call score. GQ, when present, caps the absolute score at the log odds implied by its error probability. Nonpositive odds are excluded. Site QUAL is not a substitute for individual GQ.

## Placement

The reference assigns each retained SNP to one incoming edge. Each node represents a possible endpoint. All endpoints start with equal weight. Assuming independent sites conditional on the path, the all-ancestral likelihood is a common factor. Cancelling it gives

$$
L_v = L_{\mathrm{parent}(v)} + \sum_{j\in v}x_j,\qquad L_{\mathrm{root}}=0.
$$

Write $T_v$ for the subtree rooted at $v$. Its share of the weight is

$$
m_v = \frac{\sum_{u\in T_v}\exp L_u}{\sum_u \exp L_u}.
$$

The call is the deepest node with $m_v>1/2$ and a positive sum on its own edge. Two disjoint subtrees cannot both hold a majority. If no branch qualifies the result is unresolved. Densely sampled subtrees have more prior weight, so a change of reference can move a call. These weights are conditional on the model and tree. They do not measure accuracy in a population.

### Stability

Dropping site $j$ on edge $w$ multiplies the weight of $T_w$ by $\exp(-x_j)$. With $c=\exp(-x_j)-1$, the new share is

$$
m'_v=\frac{m_v+c\,m(T_v\cap T_w)}{1+c\,m_w}.
$$

The intersection is empty or one of the two subtrees. The stable branch is the deepest node whose direct evidence stays positive and whose share stays above half after every single-site deletion. The other scores remain fixed. This test misses errors shared across sites.

## Molecular calibration for BAM

The local reader uses one sample and the GRCh37 Y contig. It discards low mapping quality (below 30), low base quality (below 20), missing quality, duplicate flags, secondary and supplementary alignments, failed quality checks and ambiguous pair spans. Fragments with matching outer coordinates form a family. At each position, agreement within a family contributes one observation, chosen by base then mapping quality. Disagreement removes that family at that position. Equal endpoints can merge distinct molecules.

For direct placement at least 90% of all observed families at a site must agree on one of the two catalogued bases. Only bases matching those two alleles contribute to the site likelihood. Other observations remain available to estimate noise.

### Emissions

Let $e_b=10^{-Q_b/10}$ and $e_m=10^{-Q_m/10}$. Assume a uniform base on misalignment and equal probabilities for the three wrong bases on a sequencing error. Define

$$
b=(1-e_m)e_b/3+e_m/4,\qquad c=(1-e_m)(1-4e_b/3).
$$

For C→T use distance $s$ from the left fragment end. For G→A use the right end, in reference orientation. The fixed terminal component is $d=0.2\exp(-s/2)$. A common residual parameter $f$ changes that rate to $r=d+(1-d)f$. For a candidate base $a$, let $g(a)$ convert C to T and G to A and leave other bases unchanged. For observed base $y$,

$$
P(y\mid a)= b+c\left[(1-r)\mathbf{1}_{y=a}+r\mathbf{1}_{y=g(a)}\right].
$$

Sum the log ratios across retained families before applying the polarity mixture. The terminal curve is a working assumption for double-stranded libraries. Protocols, end trimming and treatment can change the true profile.

### Which observations can estimate the residual rate?

First place the sample with $f=0$. Consider a site on a branch disjoint from the initial stable subtree, with ancestral C or G and a derived allele different from the damage product. For example, on a C/A marker a T matches neither tree allele. Under the assumed placement the ancestral base is expected. The indicator $z_i$ of a damage product at a control has probability

$$
p_i(f)=b_i+c_i[d_i+(1-d_i)f].
$$

Maximize the sum of Bernoulli log likelihoods over $0\le f<1$. Each term is concave because $p_i$ is affine. Use zero if the derivative there is nonpositive. Otherwise find the derivative’s zero by bisection, approaching one from below if needed. With no stable branch or no controls, retain zero. Recompute the likelihoods and place once more.

This is a plug-in estimate. It depends on the initial placement, assumes the chosen controls carry ancestral alleles and treats their observations as independent. A small control set can yield an extreme estimate. The residual rate can reflect several processes and cannot identify contamination or date a sample.

### Optional holdout

The local reader assigns each coordinate family deterministically to one of 100 buckets. In reserve mode buckets 0–19 supply both the calibration and placement. The remaining families check the called edge against its parent using the fixed terminal model. Log odds at least $\log(99)$ support the edge and at most $-\log(99)$ contradict it. A smaller magnitude is uncertain. An edge with no scored evidence is unobserved. This check never changes the call.
