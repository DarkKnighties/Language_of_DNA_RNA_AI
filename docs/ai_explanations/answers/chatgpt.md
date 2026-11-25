# Tool: ChatGPT \| Model: GPT-6 \| Date: 2026-11-22

# Analysis of the 11 bacterial genome experiments

The central pattern across these experiments is that **DNA contains
statistical structure at several different levels, but the ability to
detect that structure does not automatically mean a model has learned
biological function.**

I would distinguish four levels of information:

1.  **Composition:** nucleotide and k-mer frequencies, GC content and
    codon usage.
2.  **Local grammar:** dependencies between neighbouring nucleotides
    that cannot be explained by shorter k-mer frequencies.
3.  **Biological context:** coding frames, regulatory regions, motifs
    and sequence organization.
4.  **Dataset-specific information:** phylogeny, genome collection
    procedures and sequencing or annotation biases.

These distinctions are important because several experiments demonstrate
that a model can achieve impressive predictive performance by exploiting
statistical regularities without necessarily learning the biological
mechanism responsible for them.

------------------------------------------------------------------------

## Observation 1: Classifying genomes by label

**Best explanation**

The classifier is probably learning a combination of phylogenetic and
submitting-project signatures rather than pathogenicity itself.

There are several strong indications:

-   Random genome folds give AUC 0.79, suggesting that the 6-mer
    frequencies contain information correlated with the labels.
-   Holding out BioProjects or phylogenetic groups reduces performance
    to 0.72.
-   Within a single pathogenicity label, 6-mer frequencies predict the
    submitting project with AUC 0.86--0.98. This demonstrates that
    project-specific information is strongly encoded in the genome
    representations.
-   Most importantly, when both phylogenetic groups and submitting
    projects are excluded, AUC falls to 0.49.

The last result is particularly revealing. The model loses essentially
all predictive ability when the project-associated and phylogenetic
information available during training is removed.

Another important issue is that no BioProject contains both HP and NHP
genomes. Therefore, pathogenicity label and submitting project are
confounded. The model cannot reliably distinguish a genuine
pathogenicity-associated genomic signature from differences associated
with how the genomes were collected.

The random-removal control (AUC 0.61--0.65) suggests that simply
reducing training data also hurts performance, but does not explain the
complete collapse to chance.

**Alternative explanation**

There could be genuine pathogenicity-associated genomic features that
are shared within phylogenetic groups but absent or substantially
different in the held-out groups.

Alternatively, the combined split may introduce a substantial
distribution shift, making the test genomes unusually different from the
training genomes.

**Computational test**

1.  Train a classifier to predict BioProject identity using only genomic
    k-mer frequencies.
2.  Train another classifier to predict pathogenicity after controlling
    for GC content, genome size and phylogenetic similarity.
3.  Compare performance under:
    -   Random genome splitting.
    -   Leave-one-project-out validation.
    -   Leave-one-phylogenetic-group-out validation.
    -   Combined project and phylogenetic exclusion.
4.  Examine whether the pathogenicity-associated coefficients remain
    stable across independent projects.

A particularly useful additional experiment would be to obtain genomes
from projects containing both HP and NHP isolates. This would allow
within-project comparisons, although the current dataset cannot provide
that comparison.

**Interpretation:** The existing results do not establish that the model
has learned pathogenicity-related biology. Dataset provenance and
evolutionary relationships are major competing explanations.

------------------------------------------------------------------------

## Observation 2: Real DNA vs shuffled DNA

**Best explanation**

Real DNA contains dependencies extending beyond short k-mer frequencies,
and CNNs are substantially better at detecting these dependencies than a
linear model of 6-mer counts.

Consider the logistic regression results:

  Preserved information       AUC
  ----------------------- -------
  Up to 3-mers              0.935
  Up to 4-mers              0.826
  Up to 5-mers              0.608

As the shuffle preserves increasingly longer words, the logistic
regression loses its ability to distinguish real DNA from shuffled DNA.

This makes sense because preserving 5-mer frequencies already preserves
considerable local sequence information. The remaining signal must
involve information not adequately represented by those frequencies.

However, the CNN retains an AUC of 0.913 against the 5-mer shuffle.

This suggests that the CNN is detecting higher-order arrangements and
dependencies between nucleotides that are not captured by simply
counting 6-mers.

Possible sources include:

-   Codon periodicity.
-   Longer sequence motifs.
-   Dependencies between separated local patterns.
-   Coding and non-coding sequence organization.
-   Repeated or structured genomic elements.

The CNN can recognize combinations of local patterns and their
arrangements, whereas logistic regression on k-mer counts primarily
measures their individual frequencies.

**Alternative explanation**

The CNN might be exploiting artifacts introduced by the shuffling
algorithm rather than biologically meaningful sequence grammar.

For example, the shuffle procedure might alter boundary distributions,
long-range correlations or local transition patterns in a way that is
detectable by convolutional filters.

**Computational test**

Generate multiple independent shuffled datasets using different
algorithms.

For each shuffle:

1.  Preserve exactly the same 5-mer frequencies.
2.  Randomize higher-order sequence arrangements.
3.  Ensure that the shuffling process does not introduce systematic
    boundary artifacts.
4.  Train and evaluate the CNN on held-out genomes.
5.  Compare CNN performance across shuffle algorithms.

Also compare CNN predictions with features describing codon periodicity,
repeat structure and longer-range nucleotide dependencies.

If the CNN continues to distinguish real DNA from all appropriately
controlled 5-mer shuffles, this supports the hypothesis that it
recognizes higher-order genomic organization.

------------------------------------------------------------------------

## Observation 3: Which features close the gap?

**Best explanation**

The strongest missing information is likely related to reading-frame
structure and codon periodicity.

The most interesting result is:

  Feature representation           AUC
  ---------------------------- -------
  6-mers, strands merged         0.608
  Strand-specific 8-mers         0.628
  Position-modulo-3 features     0.882
  CNN                            0.913

The position-modulo-3 features produce a substantial improvement.

This is biologically meaningful because protein-coding bacterial genes
are read in triplets.

For example, nucleotide positions in a coding sequence have different
statistical roles:

-   Position 0: first nucleotide of a codon.
-   Position 1: second nucleotide of a codon.
-   Position 2: third nucleotide of a codon.

These positions are not statistically interchangeable.

The third codon position, for example, is often more variable because of
genetic-code degeneracy and synonymous substitutions.

Consequently, the frequency of short nucleotide words depends on their
position within the reading frame.

Ordinary 6-mer counts lose some of this information because they
aggregate words without explicitly representing their codon phase.

The strong performance of the position-modulo-3 representation suggests
that the model benefits from knowing how nucleotide patterns align with
the three-base coding structure.

The CNN probably learns some of this periodic structure automatically.

**Alternative explanation**

The improvement might not be entirely due to translation-related codon
structure.

It could arise from other periodic sequence properties, such as:

-   Replication-associated nucleotide biases.
-   Systematic sequence orientation.
-   Local compositional differences.
-   Features introduced by how the windows were generated.

There is also an important feature-engineering consideration: sorting
the three positional counts removes their explicit phase identities.
Therefore, the result establishes that phase-related frequency
information matters, but does not establish that the classifier
identifies a particular biological reading frame.

**Computational test**

Perform the following experiments:

1.  Train a classifier using the three modulo-3 positional feature
    groups without sorting them.
2.  Train another classifier after randomly permuting the nucleotide
    positions within each window.
3.  Compare performance on coding and non-coding regions separately.
4.  Repeat the experiment after reverse-complementing sequences.
5.  Compare models using correctly annotated coding frames against
    models using randomly shifted reading frames.

If correctly aligned coding sequences consistently produce higher AUC
than randomly shifted frames, this would strongly support the
codon-periodicity explanation.

------------------------------------------------------------------------

## Observation 4: Two kinds of region

**Best explanation**

Coding regions and intergenic regions contain different types of
sequence organization, and different models are sensitive to different
types of structure.

The results show two distinct patterns.

**Inside predicted genes**

Position-modulo-3 features achieve:

-   0.849 AUC for 100 bp windows.
-   0.965 AUC for 200 bp windows.

This strongly supports the presence of codon-related periodicity in
coding sequences.

The improvement with window length is also reasonable: longer windows
provide more codons, allowing periodic patterns to become statistically
clearer.

**Between predicted genes**

Position-modulo-3 features perform poorly:

-   0.530 AUC for 100 bp windows.
-   0.562 AUC for 200 bp windows.

However, strand-specific 8-mers achieve 0.774 and 0.892 respectively.

This suggests that intergenic regions contain sequence patterns that are
better represented by longer, orientation-sensitive motifs than by codon
periodicity.

Possible sources include:

-   Transcription-factor binding sites.
-   Promoter-associated sequences.
-   Transcription termination signals.
-   Regulatory elements.
-   Repeated DNA elements.

The CNN performs well in both regions, suggesting that it can recognize
multiple types of local sequence organization.

**Alternative explanation**

The difference could partly reflect biases in gene prediction.

Some regions classified as intergenic may contain unannotated genes,
while predicted coding regions may include errors or incomplete gene
boundaries.

Differences in nucleotide composition and GC content could also
contribute to the observed results.

**Computational test**

Repeat the experiment using independently predicted coding regions and
compare the results.

Then:

1.  Divide coding regions into their three reading-frame positions.
2.  Test whether modulo-3 periodicity is present.
3.  Examine intergenic regions for enriched strand-specific motifs.
4.  Compare motif enrichment between forward and reverse orientations.
5.  Repeat the analysis using windows matched for GC content and length.

If coding regions consistently show strong three-base periodicity while
intergenic regions show orientation-dependent motifs, this supports the
proposed distinction.

------------------------------------------------------------------------

## Observation 5: Over-represented words between the regions

**Best explanation**

Intergenic regions appear to contain concentrated sequence motifs,
potentially associated with regulatory functions or other conserved
non-coding elements.

Consider the strongest enrichments:

  8-mer        Real / shuffled   Approx. enrichment
  ---------- ----------------- --------------------
  GATGCGGC           824 / 182                4.53×
  CCGCATCC           805 / 150                5.37×
  ATGCGGCG           773 / 164                4.71×
  CTGAGCTA           691 / 111                6.23×
  ATTCGAAC            516 / 99                5.21×
  AGGTTCGA            489 / 89                5.49×

These motifs occur substantially more frequently in real intergenic
sequences than in their shuffled counterparts.

The fact that enrichment is concentrated in relatively few 8-mers,
compared with the weaker and more distributed enrichment inside genes,
suggests that intergenic sequences contain particular recurring
patterns.

One possible explanation is that these patterns represent DNA-binding
sites or regulatory elements. Such sequences may be recognized by
proteins involved in transcription regulation.

Another possibility is that they represent conserved elements associated
with replication, mobile genetic elements or other non-coding functions.

The reverse-complement merging is also relevant: it combines occurrences
from both orientations, which is reasonable when investigating
double-stranded DNA motifs.

However, enrichment alone does not establish biological function.

**Alternative explanation**

The motifs could result from:

-   GC-rich local sequence composition.
-   Repeated DNA elements.
-   Restriction-site-like sequence patterns.
-   Uneven genomic composition.
-   Biases in the gene-finding procedure.

For example, a motif may appear enriched simply because its nucleotide
composition is favoured in a particular genomic region.

**Computational test**

Perform a motif-enrichment analysis with additional controls:

1.  Calculate the GC content of each intergenic window.
2.  Generate GC-matched shuffled sequences.
3.  Preserve dinucleotide or trinucleotide frequencies.
4.  Count the occurrences of the identified 8-mers in real and shuffled
    sequences.
5.  Determine whether the motifs cluster in particular genomic
    locations.
6.  Examine whether occurrences are concentrated near predicted gene
    starts or ends.

Also investigate whether the motifs occur repeatedly in the same
orientation relative to neighbouring genes.

If enrichment remains significant after controlling for local nucleotide
composition and shorter k-mer frequencies, the case for genuine
higher-order sequence motifs becomes stronger.

------------------------------------------------------------------------

## Observation 6: Word embeddings of 3-letter words

**Best explanation**

The embeddings capture relationships between codons that are influenced
by the genetic code and nucleotide composition, but they also capture
statistical relationships unrelated to amino-acid identity.

The most important observation is that codons encoding the same amino
acid tend to have more similar embedding vectors.

For codon text:

-   Same-amino-acid cosine similarity: 0.18.
-   Other-amino-acid cosine similarity: -0.02.
-   AUC: 0.72.
-   Same-amino-acid nearest neighbour: 0.44.

This suggests that word2vec has learned some statistical structure
related to the genetic code.

The shuffled controls help explain what is happening.

**Shuffled within gene**

AUC remains 0.62, compared with 0.72 for the original codon text.

This means that some information survives even after codon order is
destroyed.

A likely explanation is codon composition and gene-specific codon usage.
Different genes can have different synonymous codon frequencies,
influenced by factors such as expression and genomic nucleotide
composition.

**Shuffled across genes**

AUC falls to 0.46, indicating that preserving the overall collection of
codons while destroying gene-specific organization removes much of the
signal.

**Genome text k=3**

This produces an even higher AUC of 0.79.

This is particularly interesting because the corpus is not restricted to
correctly aligned coding triplets.

A likely explanation is that the genome contains overlapping
three-nucleotide patterns from all reading frames, capturing broad
compositional and sequence-context information.

Some of these patterns correlate with amino-acid groupings because of
the structure of the genetic code itself.

Therefore, the embeddings do not necessarily understand amino acids.
They learn statistical similarities between nucleotide triplets that
happen to correlate with amino-acid identity.

**Alternative explanation**

The apparent amino-acid relationships may largely arise from GC content
and codon-family composition.

For example, codons encoding the same amino acid frequently share
nucleotide positions. This can create similarity even without learning
any meaningful biological context.

Another possibility is that word2vec is learning gene-specific codon
usage patterns rather than relationships between codons based on
translation.

**Computational test**

Construct a controlled embedding experiment:

1.  Train embeddings on the original coding sequences.
2.  Train embeddings on sequences with synonymous codons randomly
    replaced while preserving amino-acid sequences.
3.  Train embeddings on sequences with codon frequencies preserved but
    gene-level composition randomized.
4.  Compare same-amino-acid versus different-amino-acid cosine
    similarities.
5.  Repeat after controlling for GC content and codon composition.

Additionally, evaluate whether nearest-neighbour relationships remain
meaningful when codons with similar nucleotide composition are compared.

If same-amino-acid relationships persist after controlling for
nucleotide composition, this provides stronger evidence that the
embeddings capture genetic-code-related structure.

------------------------------------------------------------------------

## Observation 7: Predictability of the next letter

**Best explanation**

Bacterial DNA exhibits local statistical dependencies, but the
information gained from extending the preceding nucleotide context
becomes progressively smaller.

The conditional entropy decreases as more preceding nucleotides are
provided:

  Previous letters     Conditional entropy
  ------------------ ---------------------
  0                             2.000 bits
  1                             1.982 bits
  2                             1.964 bits
  3                             1.952 bits
  4                             1.945 bits
  5                             1.938 bits
  6                             1.933 bits
  7                             1.927 bits

For a completely random four-letter sequence, the next nucleotide has
entropy:

\[ H(X)=`\log`{=tex}\_2(4)=2`\text{ bits}`{=tex} \]

The observed reduction indicates that knowing preceding nucleotides
provides information about the next nucleotide.

However, the reduction is relatively small.

Even after observing seven preceding letters, the entropy is 1.927 bits.

This suggests that bacterial DNA is not governed by a simple
deterministic local grammar.

Instead, it contains weak but measurable local dependencies.

Possible contributors include:

-   GC-content biases.
-   Dinucleotide and trinucleotide preferences.
-   Codon usage.
-   Sequence motifs.
-   Local genomic composition.

The gradual reduction also suggests that dependencies are distributed
across multiple context lengths rather than being confined to a single
short sequence pattern.

**Alternative explanation**

The entropy reduction might partly reflect statistical estimation
effects.

For example:

-   Finite sample sizes.
-   Uneven nucleotide composition.
-   Different GC content between genomic regions.
-   Mixing coding and non-coding sequences.

A pooled estimate may also conceal substantial differences between
genomic regions.

**Computational test**

Calculate conditional entropy separately for:

1.  Coding regions.
2.  Intergenic regions.
3.  Different GC-content ranges.
4.  Different bacterial genomes.

Then compare the observed entropy with simulated sequences generated
using first-, second- and higher-order Markov models.

If real sequences consistently have lower conditional entropy than
appropriately fitted Markov models, this would indicate dependencies
beyond those captured by the corresponding Markov order.

A held-out evaluation is particularly important to avoid mistaking
entropy-estimation bias for genuine predictability.

------------------------------------------------------------------------

## Observation 8: Surprising 4-letter words

**Best explanation**

The bacterial genomes contain tetranucleotide-frequency patterns that
cannot be fully explained by the lower-order nucleotide statistics
represented by the fitted Markov model.

The model already knows the frequencies of all 3-letter words.

Nevertheless, certain 4-letter words occur much less frequently than
expected, while others occur more frequently.

For example:

  4-mer     Observed / expected Interpretation
  ------- --------------------- ----------------------------
  CTAG                     0.29 Strongly under-represented
  GGCC                     0.57 Under-represented
  TATA                     0.70 Under-represented
  CTAC                     1.36 Over-represented
  CTTC                     1.33 Over-represented
  CGCC                     1.25 Over-represented

This suggests that the probability of observing a nucleotide depends on
more than the shorter sequence statistics captured by the model.

Possible explanations include:

-   Higher-order sequence dependencies.
-   DNA-binding protein preferences.
-   Restriction-modification systems.
-   Mutational biases.
-   Codon-related constraints.
-   Local sequence composition.

For example, bacterial restriction-modification systems can influence
the abundance of particular short DNA motifs.

However, the results do not establish that any specific
under-represented word is a restriction site.

**Alternative explanation**

The deviations might arise from heterogeneous genomic composition.

For example, combining coding regions, intergenic regions and genomic
regions with different GC content can produce tetranucleotide
distributions that differ from those predicted by a single homogeneous
Markov model.

The deviations could also reflect reverse-complement handling or
finite-sample variation.

**Computational test**

Fit separate Markov models to:

1.  Coding regions.
2.  Intergenic regions.
3.  GC-matched genomic segments.
4.  Individual genomes rather than pooled sequences.

Then calculate observed-to-expected tetranucleotide ratios independently
for each group.

Use bootstrap resampling to establish whether the deviations are
statistically significant.

If the same tetranucleotide preferences persist within compositionally
homogeneous regions and across independent genomes, this supports
genuine higher-order sequence constraints.

------------------------------------------------------------------------

## Observation 9: Transformers vs convolution

**Best explanation**

The CNN has learned useful local sequence patterns, while the
nucleotide-level transformer has failed to learn a useful representation
under the current training configuration.

The results are particularly interesting:

  Model                         5-mer shuffle   4-mer shuffle   3-mer shuffle
  --------------------------- --------------- --------------- ---------------
  6-mer logistic regression             0.608           0.826           0.935
  CNN                                   0.913           0.934           0.964
  Transformer (6-mer)                   0.603           0.836           0.940
  Transformer (nucleotide)              0.492           0.497           0.502

There are three important observations.

**1. The 6-mer transformer behaves similarly to logistic regression.**

Its AUC is 0.603 against the 5-mer shuffle and 0.836 against the 4-mer
shuffle.

This indicates that the transformer using overlapping 6-mer tokens is
capable of exploiting some local sequence information.

**2. The CNN performs substantially better against the 5-mer shuffle.**

Its AUC of 0.913 suggests that it recognizes higher-order local patterns
beyond simple k-mer frequencies.

Convolutional layers have an inductive bias towards local patterns,
making them well suited to detecting short motifs and repeated local
arrangements.

**3. The nucleotide-level transformer performs at chance.**

This is not evidence that individual nucleotides contain no learnable
information.

The CNN demonstrates otherwise.

Instead, the nucleotide transformer may be suffering from:

-   An unsuitable architecture.
-   Insufficient training.
-   Optimization difficulties.
-   An inadequate positional representation.
-   An inappropriate learning rate.
-   Insufficient model capacity or training data.

The tokenization strategy also matters. Overlapping 6-mer tokens provide
local context directly, whereas nucleotide tokens require the model to
learn these relationships from individual bases.

**Alternative explanation**

The difference might arise from unequal model capacity, computational
budgets or hyperparameter tuning rather than an inherent advantage of
CNNs over transformers.

The nucleotide transformer may simply need a better training
configuration.

**Computational test**

Perform a controlled architecture comparison:

1.  Keep the training and testing genomes identical.
2.  Match the training budget and approximately match model capacity.
3.  Train multiple nucleotide-level transformers with different context
    lengths and positional encodings.
4.  Compare against CNNs with equivalent training budgets.
5.  Repeat across multiple random seeds.
6.  Evaluate on the same independently generated shuffle datasets.

If nucleotide transformers still perform near chance while CNNs remain
strong after appropriate tuning, the evidence for a CNN advantage in
this particular task becomes stronger.

Importantly, the current results demonstrate a failure of the tested
nucleotide-transformer configuration, not a general limitation of
transformers.

------------------------------------------------------------------------

## Observation 10: Other species

**Best explanation**

The CNN has learned sequence properties that generalize across bacterial
species, whereas the other representations are more sensitive to
species-specific sequence statistics or training configuration.

The strongest evidence is the CNN's performance against 5-mer shuffles:

  Species            CNN AUC
  ---------------- ---------
  Bacillus             0.817
  E. coli              0.913
  Klebsiella           0.929
  Mycobacterium        0.940
  Pseudomonas          0.971
  Salmonella           0.922
  Staphylococcus       0.728

The CNN performs above chance in every tested species.

This is remarkable because the models were trained only on the first
species.

A plausible explanation is that bacterial genomes share some fundamental
sequence properties:

-   Coding sequences exhibit codon-related structure.
-   DNA contains local sequence dependencies.
-   Regulatory sequences contain recurring motifs.
-   Genome organization introduces non-random nucleotide patterns.

The CNN may have learned general statistical features associated with
real bacterial DNA rather than memorizing particular sequences from the
original species.

However, the results are not equally strong for every architecture.

The logistic regression and 6-mer transformer often perform close to
chance against 5-mer shuffles.

Their performance improves considerably against 4-mer shuffles in some
species, particularly E. coli and Salmonella.

The nucleotide-level transformer remains at chance throughout.

This reinforces the possibility that the CNN learns richer sequence
representations than the frequency-based model or the tested nucleotide
transformer.

An important detail is the relationship with GC content.

The species have different GC compositions, yet the CNN performs well
across the range. This suggests that GC content alone is unlikely to
explain all of its predictive performance.

**Alternative explanation**

The CNN might be learning characteristics of the particular shuffling
procedure rather than universal biological grammar.

For example, if the shuffle procedure introduces systematic artifacts, a
model trained on one species might recognize those artifacts in other
species too.

Another possibility is that the model recognizes differences in local
sequence composition that happen to be shared across the datasets,
rather than biologically meaningful organization.

Also, the 20-genome E. coli test set and the differing species sample
sizes mean that performance uncertainty should not be ignored.

**Computational test**

Conduct a cross-species generalization experiment with stronger
controls:

1.  Train the CNN on one bacterial species.
2.  Test on several completely independent species.
3.  Generate shuffled sequences using multiple independent algorithms.
4.  Match GC content and lower-order k-mer frequencies.
5.  Repeat using coding and intergenic regions separately.
6.  Evaluate whether performance persists when the shuffle-generation
    method changes.

Additionally, train a separate model on each species and compare its
performance with the transferred model.

If the transferred CNN consistently performs well across species and
shuffle methods, this supports the hypothesis that it has learned
generalizable statistical properties of bacterial DNA.

------------------------------------------------------------------------

## Observation 11: Words the HP/NHP classifier relies on

**Best explanation**

The classifier's strongest coefficients appear to reflect subtle
project-associated statistical differences rather than clear
pathogenicity-specific k-mer enrichment.

Consider AACATG:

-   HP frequency: 0.000487.
-   NHP frequency: 0.000483.

The difference is extremely small.

The same pattern appears for most of the listed words.

For example:

  Word       HP frequency   NHP frequency
  -------- -------------- ---------------
  AACATG         0.000487        0.000483
  AGGAAG         0.000496        0.000490
  AGGCAA         0.000550        0.000549
  GGAAGA         0.000744        0.000740
  CAGGCA         0.000915        0.000908

Despite these small frequency differences, the logistic regression
assigns coefficients pushing predictions towards HP.

The within-class project (R\^2) values are also relatively high, ranging
from 0.296 to 0.703.

This indicates that submitting-project identity explains a substantial
proportion of variation in the frequencies of these words, even among
genomes sharing the same pathogenicity label.

This is consistent with Observation 1.

A likely explanation is that the logistic regression uses many small,
correlated frequency differences to construct a decision boundary that
indirectly identifies project-associated genomic characteristics.

There is an important distinction here:

**A large logistic-regression coefficient does not necessarily indicate
a biologically important sequence motif.**

Its magnitude depends on feature scaling, correlations with other
features and the optimization process.

A word can receive a large coefficient even when its raw frequency
differs only slightly between the two classes.

**Alternative explanation**

Some of these words could genuinely be associated with
pathogenicity-related genomic characteristics, but their individual
frequency differences may be small.

Their predictive value could emerge from combinations of multiple k-mers
rather than individual motifs.

Another possibility is that the words are correlated with particular
genes or genomic regions whose distribution differs between the groups.

**Computational test**

Perform a feature-stability and project-dependence analysis:

1.  Train the logistic regression using repeated random splits.
2.  Record the coefficients of the top 6-mers across runs.
3.  Measure how frequently each word retains its coefficient direction.
4.  Calculate the relationship between each word's frequency and
    submitting-project identity.
5.  Evaluate the classifier after removing the most project-informative
    features.
6.  Compare performance under project-held-out and phylogeny-held-out
    validation.

Also calculate standardized frequency differences between HP and NHP
genomes.

If the coefficients change substantially across different project
splits, while project prediction remains strong, this supports the
hypothesis that the classifier is relying on dataset-specific
correlations.

If some features remain stable and predictive across independent
projects, they would be stronger candidates for genuine biological
associations.

------------------------------------------------------------------------

# Final synthesis: DNA as a four-letter language

If DNA is a four-letter language, these models have learned that its
**grammar is statistical rather than random**: nucleotide order, local
dependencies, codon periodicity and higher-order sequence arrangements
all contribute to its structure. Its **vocabulary** consists of
recurring k-mers and motifs, some of which correlate with codons, amino
acids and potentially regulatory functions. Its **context** matters
because the same nucleotide patterns behave differently depending on
whether they occur inside coding regions, between genes, or in
particular reading frames. CNNs appear particularly effective at
learning these local and contextual relationships, including patterns
that simple frequency-based models miss. However, these models have not
demonstrated that they understand biological meaning, identify the
function of a sequence, establish causality, or reliably distinguish
pathogenicity from dataset-specific evolutionary and collection biases.

------------------------------------------------------------------------

# Overall conclusions

I would highlight five findings as the most important across the
experiments:

1.  **Dataset bias is a serious problem.** Observation 1 and Observation
    11 show why apparently successful pathogenicity classification
    should not automatically be interpreted as biological discovery.

2.  **DNA has higher-order structure.** Observations 2, 3 and 8
    demonstrate that short k-mer frequencies cannot explain all sequence
    organization.

3.  **Biological context matters.** Observations 4, 5 and 6 suggest that
    coding and non-coding regions have different statistical properties
    and that codon relationships are reflected in sequence embeddings.

4.  **CNNs are particularly effective here.** Observations 9 and 10
    demonstrate their ability to detect patterns that generalize across
    several bacterial species, although the precise biological source of
    that generalization remains to be established.

5.  **Prediction is not understanding.** A model can recognize
    statistical regularities without identifying their biological
    function or mechanism.

**My overall assessment:** The strongest scientific result is not that
machine learning can classify DNA, but that different representations
and architectures reveal different levels of genomic organization. The
experiments provide evidence for a hierarchical statistical grammar in
bacterial DNA, while also showing why careful controls are necessary
before interpreting learned patterns biologically.
