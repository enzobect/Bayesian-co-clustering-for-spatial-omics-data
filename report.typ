// Report of project R1, Bayesian Statistics 2026/2027, Politecnico di Milano.
// Compile from the repository root: typst compile report.typ
// Figures are in report_figures/ (copied from ../figures_* of the runs).

#set document(
  title: "Bayesian co-clustering for spatial omics data",
  author: (
    "Vittoria Mariani", "Marco Toletti", "Rona Elias",
    "Kasra Khoshjou", "Enzo Lucas Bect", "Gregoire Jean Genouville",
  ),
)
#set page(paper: "a4", margin: (x: 2.3cm, y: 2.4cm), numbering: "1")
#set text(size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.62em)
#set heading(numbering: "1.1")
#set math.equation(numbering: "(1)")
#show heading.where(level: 1): it => { v(0.6em); it; v(0.25em) }
#show figure.caption: set text(size: 9pt)
#show table: set text(size: 9pt)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt) } else { none }, inset: (x: 5pt, y: 3.5pt))
#show table.cell.where(y: 0): set text(weight: "bold")

// ---------------------------------------------------------------- title
#align(center)[
  #v(0.5cm)
  #text(size: 9pt, tracking: 0.05em)[POLITECNICO DI MILANO · BAYESIAN STATISTICS 2026/2027 · PROJECT R1]
  #v(0.4cm)
  #text(size: 20pt, weight: "bold")[Bayesian co-clustering for spatial omics data]
  #v(0.3cm)
  #text(size: 11pt)[
    Vittoria Mariani · Marco Toletti · Rona Elias · Kasra Khoshjou · Enzo Lucas Bect · Gregoire Jean Genouville
  ]
  #v(0.4cm)
]

#block(inset: (x: 1.2cm))[
  #set text(size: 9.5pt)
  *Abstract.* We built a Bayesian co-clustering model for a Visium HD section of human ovarian carcinoma (124,504 spatial bins × 500 genes). It partitions the bins into tissue regions and the genes into modules at the same time. Each (region, module) block has its own Gaussian mean and variance. A Potts prior on the bin labels makes neighbouring bins tend to share a region. We wrote a GPU Gibbs sampler in Julia, a post-processing pipeline (label switching, SALSO point estimates, residual Moran's $I$, block normality checks) and an evaluation of the collapsed log-posterior. The model finds clear, spatially coherent regions and gene modules that are over- or under-expressed in specific regions. The main finding, though, is about inference. The posterior has many well-separated modes. The single-site Gibbs sampler climbs to the mode nearest its starting point and never leaves it, whatever the run length or the Potts strength $beta$. Chains that start apart never meet, and chains from random starts end in modes that are $10^5$ to $10^6$ log-units worse than those reached from k-means starts. A cheap multi-start screening (32 k-means starts, ranked after 1,000 iterations) reliably finds better modes, but does not make the chains converge. We also found that per-bin centering is needed to keep sequencing depth from creating clusters, that the model always uses every cluster it is given, and that $beta$ changes how compact the map is but not how well the model fits the data. We describe what we did, why, and what we learned from each step.
]

// ---------------------------------------------------------------- 1
= Introduction: the question

Spatial transcriptomics measures the expression of thousands of genes at thousands of locations of a tissue section. In Visium HD the section lies on a chip and the counts are aggregated into small bins (below, "spots"), each with known coordinates. The data form a matrix $X$ with one row per spot and one column per gene, plus a neighbourhood graph between spots.

These data have structure along both dimensions. Tissue regions differ in their molecular profiles, and groups of genes behave alike across those regions. The project, as proposed by the tutor, asks for a *Bayesian co-clustering model* that identifies at the same time:

- *tissue regions*: groups of spots with a similar molecular profile, which should also be spatially coherent;
- *gene modules*: groups of genes with similar expression patterns across regions, so that we can say which modules are clearly over- or under-expressed in which regions.

We chose a Bayesian model for three reasons. It gives a full posterior over the two partitions, so in principle it says how certain each assignment is. Spatial information enters naturally through the prior on the spot labels. And shrinkage priors can show which blocks carry no signal. The reference points were the co-clustering models of Sottosanti & Risso (2023) and Sottosanti et al. (2025) and the BISON model (Zhu et al., 2025), which also co-clusters spatial omics data with a Markov random field on the spots.

The project followed the steps set out at the start: understand the data, write a model, add space, implement the MCMC, then look at the results. In practice the most informative part of the work was the last step. Checking whether the sampler actually explored the posterior changed how we read every other result. This report follows that path.

// ---------------------------------------------------------------- 2
= Data and preprocessing

*Data.* We first explored a small mouse brain dataset (4,700 bins), then moved to a Visium HD section of *human ovarian carcinoma*. We kept the *500 genes with the highest variance* and all *124,504 hexagonal bins*. Every bin has at most 6 neighbours on the hexagonal grid. The matrix therefore has about 62 million entries, which shaped many computational choices.

*Transformation.* The raw values are counts with many zeros and a long right tail, so we work with $log(1 + x_(i j))$.

*Centering: a choice that turned out to matter.* After the third meeting we centered the data so that 0 means "neither over- nor under-expressed". The first version subtracted the global mean of the matrix. The results of the first full run (@sec:depth) showed that this lets *sequencing depth* create clusters. Spots with few total counts are low on every gene, and the model groups them as a "region" even though they reflect a technical factor. The final analyses therefore use *per-spot centering*:
$
  y_(i j) = log(1 + x_(i j)) - 1/J sum_(j'=1)^J log(1 + x_(i j')), quad i = 1, dots, N, quad j = 1, dots, J,
$
with $N = 124,504$ and $J = 500$. Each spot is then described by its relative profile across genes, not by its overall level.

// ---------------------------------------------------------------- 3
= The model

Let $w_i in {1, dots, R}$ be the region (spot cluster) of spot $i$, and $z_j in {1, dots, K}$ the module (gene cluster) of gene $j$. A pair $(r, k)$ defines a *block* (bicluster). The model is
$
  y_(i j) | w_i = r, z_j = k, mu, sigma^2 & ~ cal(N)(mu_(r k), sigma^2_(r k)) quad "independently", \
  (mu_(r k), sigma^2_(r k)) & ~ "NIG"(mu_0, lambda, alpha_0, beta_0): quad mu_(r k) | sigma^2_(r k) ~ cal(N)(mu_0, sigma^2_(r k) slash lambda), quad sigma^2_(r k) ~ "IG"(alpha_0, beta_0), \
  z_j & ~ "Categorical"(pi) quad "independently", \
  p(bold(w) | beta) & prop exp(beta sum_(i tilde.op i') bb(1)[w_i = w_(i')]),
$ <eq:model>
where $i tilde.op i'$ runs over neighbouring pairs of spots. We used $mu_0 = 0$ (the data are centered), $lambda = alpha_0 = beta_0 = 1$, uniform $pi$, and $R = K = 20$ unless stated otherwise.

*Why these choices.*
- _Gaussian blocks on log-counts._ This keeps the model conditionally conjugate, so every step of the sampler is an exact Gibbs draw. Early on we wrote down a Poisson model with spot and gene size factors, as in BISON. With most counts at zero the simulated intensities were tiny, so we moved to the Gaussian model on transformed data, which was simpler to implement at this scale. Its weak points (discreteness, zeros) are checked in @sec:checks.
- _Potts prior on the spots, independent prior on the genes._ Space enters only through the spot labels. Neighbouring spots are encouraged to share a region, with strength $beta$. Genes have no spatial position, so their labels are exchangeable.
- _Fixed $R$ and $K$._ They are upper bounds on the number of clusters: a cluster may stay empty. As @sec:nclusters shows, in practice the model fills every cluster.

*Shrinkage (optional extension).* To identify uninteresting blocks we also implemented a horseshoe prior on the block means (Carvalho et al., 2010):
$
  mu_(r k) | sigma^2_(r k), lambda_(r k), tau^2 ~ cal(N)(mu_0, sigma^2_(r k) tau^2 lambda_(r k)), quad sqrt(lambda_(r k)) ~ cal(C)^+(0, 1), quad tau ~ cal(C)^+(0, 1).
$
Writing the half-Cauchy priors as inverse-gamma mixtures with auxiliary variables (Makalic & Schmidt, 2016) keeps the model conditionally conjugate, so the sampler stays a pure Gibbs sampler. All runs below use it.

// ---------------------------------------------------------------- 4
= Posterior computation

== Gibbs sampler

Every full conditional is available in closed form, and one iteration has three steps.

+ *Block parameters.* $(mu_(r k), sigma^2_(r k))$ follow a NIG full conditional that depends on the block through its size, mean and sum of squared deviations. An empty block is drawn from its prior.
+ *Gene labels.* Given $bold(w)$ the genes are conditionally independent:
  $p(z_j = k | dots) prop pi_k product_(i=1)^N cal(N)(y_(i j); mu_(w_i k), sigma^2_(w_i k))$,
  which needs only the per-region sums and sums of squares of gene $j$.
+ *Spot labels.* With $n_i (r)$ the number of neighbours of $i$ labelled $r$,
  $
    p(w_i = r | dots) prop exp(beta n_i (r)) product_(j=1)^J cal(N)(y_(i j); mu_(r z_j), sigma^2_(r z_j)).
  $ <eq:wcond>

== Making it run on 124,504 × 500

The first CPU implementation (written by several team members, then multithreaded) was too slow for the full section. We wrote a GPU version (CUDA.jl, on one RTX 4060 laptop GPU):

- the likelihood terms are computed with matrix products against one-hot label matrices;
- all genes are updated at once, since they are conditionally independent;
- spots are updated with *chromatic Gibbs*. A greedy colouring of the neighbourhood graph splits the spots into classes with no two neighbours in the same class. Within a class the conditionals @eq:wcond do not depend on each other, so a whole class is sampled in parallel, and the result is still a valid Gibbs sampler for the Potts model;
- categorical draws use the Gumbel-max trick, and several chains share the GPU on separate streams.

One iteration takes about 40–50 ms, so a 3,000-iteration chain runs in a few minutes. Most of the wall-clock time goes into post-processing.

== Starting points

Chains can start from random labels, from the same k-means partition of spots and genes (`kmeans`), each from its own k-means partition with a different seed (`kmeans_per_chain`), or from a given list of k-means seeds (`kmeans_seeds`, used for the multi-start runs of @sec:multistart). We added the k-means options to understand the behaviour described in @sec:mixing, and they turned out to be essential.

// ---------------------------------------------------------------- 5
= Post-processing and diagnostics

*Label switching.* Labels are arbitrary, so raw posterior means of $mu_(r k)$ are meaningless. Following the feedback of the third meeting we relabel the draws before any summary. Each draw is permuted to best match a pivot partition (linear assignment, Hungarian algorithm), the pivot is updated to the most frequent relabelled label of each spot and gene, and the two steps are repeated until the pivot stops changing. The final pivot is itself a point estimate.

*Point estimates of the partitions.* We also use SALSO (Dahl et al., 2022), which minimises the posterior expected variation-of-information (VI) loss and needs no relabelling. Within a chain the two estimates agree almost perfectly (ARI ≥ 0.99).

*Convergence.* With 4 chains per setting we compute the adjusted Rand index (ARI) between the chains' partitions and the split $hat(R)$ of the relabelled block parameters.

*Collapsed log-posterior.* $hat(R)$ shows that chains disagree but not which one is right, so we evaluate, every few iterations,
$
  log p(bold(w), bold(z) | bold(y), beta) = sum_(r, k) log m(bold(y)_(r k)) + beta sum_(i tilde.op i') bb(1)[w_i = w_(i')] + sum_j log pi_(z_j) + "const",
$
where $m(bold(y)_(r k))$ is the NIG marginal likelihood of block $(r, k)$, with $mu$ and $sigma^2$ integrated out in closed form. The Potts normalising constant is unknown but depends only on $beta$ and $R$, so values can be compared between chains with the same $beta$, $R$ and preprocessing. With the horseshoe the integral is not closed-form, so the fixed-$lambda$ NIG marginal is used. This shifts the values by a few thousand at most, far less than the differences we report.

*Model checks.* For the final partition we compute (i) the Moran's $I$ of each gene on the data and on the residuals $y_(i j) - hat(mu)_(w_i z_j)$, overall and inside each region, to see how much spatial dependence the blocks explain, and (ii) skewness, kurtosis and QQ plots of every block, to check the Gaussian assumption.

// ---------------------------------------------------------------- 6
= Results

We present the results in the order we obtained them, because each experiment was designed to answer a question raised by the previous one. @tab:runs lists the runs.

#figure(
  table(
    columns: (auto, 1fr, auto, auto, auto),
    align: (left, left, center, center, center),
    [Run], [Setting], [$beta$], [$R$], [Iterations],
    [Final run], [global centering, random starts], [2, 5, 10, 20, 33], [20], [3,000],
    [Exp. 1], [per-spot centering, random starts], [2, 5, 10, 20, 33], [20], [3,000],
    [Exp. 2 + 4], [per-spot, all chains from the same k-means start], [2, 5, 10, 20, 33], [20], [3,000],
    [Exp. 3], [per-spot, random starts], [2, 10, 33], [30], [3,000],
    [Exp. 5], [per-spot, same k-means start], [2, 10, 33], [30], [3,000],
    [Exp. 6], [per-spot, a different k-means start per chain], [2, 10, 33], [20], [6,000],
    [Exp. 7], [as Exp. 1, run longer], [2, 10], [20], [10,000],
    [Screening], [per-spot, 32 different k-means starts per $beta$], [2, 10], [20], [1,000],
    [Exp. 8], [per-spot, the 4 best screened starts per $beta$], [2, 10], [20], [6,000],
  ),
  caption: [Runs on the full section. All have $K = 20$, the horseshoe prior, 4 chains per $beta$ and a burn-in of half the run.],
) <tab:runs>

== First full run: no two chains agree <sec:first>

The first full run (global centering, random starts, 4 chains for each $beta$) produced spatial maps that looked plausible chain by chain. The chains, however, did not agree with one another:

- the ARI between the spot partitions of different chains was 0.47–0.64 for every $beta$;
- the median $hat(R)$ of the block means was between 21 and 74, and *no* block had $hat(R) < 1.1$;
- the trace plots of $mu$, $sigma^2$ and the block sizes settled within about 100 iterations, each chain at its own level, and stayed there.

Increasing $beta$ did not help: at $beta = 33$, thirty times the critical value of the prior alone ($beta_c approx 1.1$ for a 20-state Potts model on this lattice), the agreement was the worst. Pooling the chains mixed different solutions and multiplied the VI loss by about ten. At this point we had two open questions: why do the chains disagree, and is it a problem of the data, of the model or of the sampler?

== Sequencing depth and per-spot centering <sec:depth>

The block-mean heatmap of the first run had a clear warning sign. Some regions were low on *every* gene module ($mu approx -1.2$, close to the value $-1.29$ that a zero count takes after global centering). These are not tissue types but spots with few counts. The Moran's $I$ of the genes, median 0.70, was also inflated by this depth signal, shared by all genes.

With per-spot centering (Exp. 1):
- the median Moran's $I$ of the genes drops from 0.70 to 0.49, so about a third of the apparent spatial structure was depth;
- the genes with the highest spatial autocorrelation are now stromal and extracellular-matrix genes (COL11A1, MMP11, SPARC, COL3A1, TIMP3, ...), not the interferon-response genes found before;
- no region is low on every module any more. One or two regions with an almost flat profile remain: spots with nearly all zeros become flat after centering.

Per-spot centering is used from here on. It removed a technical signal, but the chains still disagreed (ARI 0.42–0.89, median $hat(R)$ 36–54), so depth was not the cause of the disagreement.

== The sampler is stuck in local modes <sec:mixing>

To separate "the posterior is multimodal" from "the sampler cannot move", we ran three tests.

*Test 1: same start (Exp. 2 + 4).* 

All 4 chains start from the same k-means partition and differ only in their random numbers. They stay together at every $beta$: ARI 0.89–0.99 and median $hat(R)$ 1.07–1.51 (@tab:conv). Each chain therefore stays in the region of the space where it starts.

*Test 2: which mode is better?* 

The collapsed log-posterior answers this (@fig:lpcompare, @tab:conv). At equal $beta$ and $R$, *every* k-means chain is 0.4 to 3.0 million log-units above *every* randomly started chain. The posterior ratio is of order $e^(-10^6)$: the random-start modes carry practically no posterior mass. Almost all of the gap comes from the likelihood, and it has a clear mechanism. From random starts some *gene clusters empty* in the first iterations (only 13–19 of 20 remain), and an empty cluster is never filled again. Its parameters are drawn from the prior, far from the data of any gene, so no gene ever moves into it. Within a set of random chains, the best chain is almost always the one that kept the most gene clusters.

*Test 3: different good starts, longer runs (Exp. 6 and 7).* 

Test 1 could only show that chains from the same start stay together. Exp. 6 starts each chain from its own k-means partition and runs 6,000 iterations. The chains *never meet* (@fig:lp6, @fig:cat). They settle within a few hundred iterations in four different modes, 70,000–370,000 log-units apart, and the diagnostics are as bad as from random starts (median $hat(R) approx 50$). The ranking of the chains at iterations 500–1,000 is already the final one, in every run. Exp. 7 repeats Exp. 1 for 10,000 iterations. At $beta = 2$ nothing changes between iterations 500 and 10,000. At $beta = 10$ the chains still climb, but by 1,000–5,000 log-units per 1,000 iterations. At that rate, closing the gap to the k-means modes would take at least 350,000 more iterations.

#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr),
    align: (center, center, center, center, center),
    [$beta$], [Random starts (Exp. 1)], [Same k-means start (Exp. 2 + 4)], [Different k-means starts (Exp. 6)], [Best 4 of 32 starts (Exp. 8)],
    [2], [0.89 / 0.62; 36], [0.98 / 0.99; 1.07], [0.63 / 0.60; 47], [0.67 / 0.68; 42],
    [5], [0.75 / 0.61; 46], [0.99 / 0.99; 1.08], [–], [–],
    [10], [0.75 / 0.62; 47], [0.97 / 0.97; 1.22], [0.72 / 0.58; 51], [0.75 / 0.65; 40],
    [20], [0.54 / 0.62; 54], [0.94 / 0.97; 1.51], [–], [–],
    [33], [0.42 / 0.78; 45], [0.89 / 1.00; 1.41], [0.68 / 0.62; 47], [–],
    table.hline(stroke: 0.4pt),
    [], [gap to best: −0.4 to −3.0 M], [gap to best: 0 to −0.31 M], [gap to best: 0 to −0.39 M], [gap to best: 0 to −0.11 M],
  ),
  caption: [Agreement between the 4 chains: mean ARI of the spot / gene partitions; median $hat(R)$ of $mu_(r k)$. Last row: distance of the chains' log-posterior from the best chain found at the same $beta$ (all runs with $R = 20$, per-spot centering; at $beta = 33$, where Exp. 8 did not run, the best chain is from Exp. 6).],
) <tab:conv>

#figure(
  image("report_figures/logpost_compare_R20.png", width: 100%),
  caption: [Log-posterior (minus the best value) of every chain with $R = 20$ and per-spot centering. Top: whole run; bottom: after burn-in. Dark and light blue: random starts (Exp. 1, 3,000 iterations; Exp. 7, 10,000 iterations). Orange, green and pink: k-means starts (Exp. 2, 4, 6). Each chain jumps up in the first few hundred iterations and then runs flat; no random chain ever reaches the k-means level.],
) <fig:lpcompare>

#figure(
  image("report_figures/logpost_exp6.png", width: 88%),
  caption: [Exp. 6: four chains, each from its own k-means start. At $beta = 2$ they settle in four separate modes within about 200 iterations; at $beta = 10$ and $33$ they keep the same order and are still slowly climbing after burn-in. No two lines ever cross.],
) <fig:lp6>

#figure(
  image("report_figures/caterpillars_exp6_b2.png", width: 82%),
  caption: [Exp. 6, $beta = 2$, after relabelling across chains: $mu$, $sigma^2$, number of spots and number of genes of four blocks. Within each chain the traces are flat noise around one level; the chains sit at different levels (for instance gene cluster 1 has 71 genes in chain 1 and 57–59 in the others). These are different partitions, not relabelled copies of the same one.],
) <fig:cat>

*Is this label switching?* 

No. Within a chain no two clusters ever swap: the traces of $mu$ and $sigma^2$ never exchange levels, and SALSO, which does not depend on labels, agrees with the relabelled estimate (ARI 0.997–0.9999). Between chains the labels are arbitrary, and relabelling handles this before chains are pooled. The differences that remain are real: the log-posterior and the ARI do not depend on how clusters are numbered, and they still differ by hundreds of thousands and by 0.3–0.5.

*Why the sampler cannot move.* 

A single spot changes the log-posterior by a few units at most, while the modes are $10^5$–$10^6$ apart. Going from one mode to another needs thousands of spots, or whole groups of genes, to move together, and each of these moves lowers the posterior on its own. A single-site Gibbs sampler will in practice never make that sequence of moves. The Potts prior cannot help either: in @eq:wcond the likelihood of a spot is a product over 500 genes, while the Potts term is at most $6 beta$. In short, the sampler finds and explores a local mode well, but it does not explore the posterior.

== Multi-start screening <sec:multistart>

If the sampler cannot move between modes, the next best thing is to start it in a good one. Since the ranking of the chains is fixed after about 1,000 iterations, we screened *32 k-means starts* (different k-means seeds) at $beta = 2$ and $10$ for 1,000 iterations each (64 chains, 20 minutes on the GPU), ranked them by their mean log-posterior over iterations 500–1,000, and ran the best 4 per $beta$ for 6,000 iterations (Exp. 8).

- *The k-means starts are very unequal.* After 1,000 iterations the best and the worst start are about 850,000 log-units apart, almost as far as the random starts. The start of Exp. 2 lies in the middle of the ranking.
- *The screening predicts the long run.* After 6,000 iterations the 4 chains are in exactly the order of the screening, at both $beta$. In 6 of the 8 chains the value at iterations 500–1,000 is within 4,300 of the screening value. In the other two, the different random numbers of the long run led from the same start to a nearby mode (14,000 and 43,500 higher).
- *It finds better modes.* The best Exp. 8 chain is 99,000 log-units above the best Exp. 6 chain at $beta = 2$, and 26,000 above it at $beta = 10$. Against the single start of Exp. 2 the gain is 307,000 and 230,000 (@fig:lp8).
- *It does not make the chains converge.* The 4 best starts lead to 4 different modes, 25,000–115,000 apart, and the diagnostics are as bad as in Exp. 6 (@tab:conv). Within each chain everything is stable: at $beta = 2$ the log-posterior is flat after burn-in, while at $beta = 10$ it still climbs slowly (by 2–5 standard deviations over the kept samples), as in Exp. 6.
- *The gains get smaller.* Going from 1 start to 4 gained about 200,000 at $beta = 2$; going from 4 starts to 32 gained another 99,000.

Screening is therefore a cheap way to choose *which* mode to report, not a way to sample the posterior.

#figure(
  image("report_figures/logpost_compare_exp8.png", width: 100%),
  caption: [Log-posterior (minus the best value) of the k-means runs: Exp. 2 (blue, same start), Exp. 6 (orange, 4 different starts) and Exp. 8 (green, the best 4 of 32 screened starts; $beta = 2$ and $10$ only). Top: whole run; bottom: after burn-in. The screened starts reach the highest modes, but they still settle in four separate modes.],
) <fig:lp8>

== The number of clusters is not estimated <sec:nclusters>

With $R = 20$ every chain uses all 20 spot clusters; with $R = 30$ (Exp. 3 and 5) every chain uses all 30, at every $beta$ and from every start. The marginal likelihood from k-means is higher with $R = 30$ by 300,000–550,000. With this much data, extra clusters always fit better, so the number of regions is set by the modeller, not estimated by the model. $R = 30$ also makes mixing worse: even chains from the same k-means start drift into sub-modes 40,000–180,000 apart (median $hat(R)$ 1.2–7.3). We therefore report $R = 20$, which gives stable and reproducible results within a mode. Ten more clusters do not reduce the residual spatial autocorrelation either (@sec:checks). Estimating the number of clusters would need a prior on it, which is a change of model.

== The role of $beta$

$beta$ does what its definition says: it controls how compact the map is. The fraction of neighbouring spots that share a label rises from 0.48 at $beta = 2$ to 0.78 at $beta = 33$, and the within-chain VI loss of the spots falls from about 0.27 to 0.08, because boundary spots switch less (@fig:beta, @fig:maps2). But $beta$ does not change how well the model fits the data. The residual Moran's $I$ is about 0.30–0.32 at every $beta$ (@tab:checks), and higher $beta$ makes mixing worse. The diagnostics therefore cannot choose $beta$. It has to be chosen for how readable the map is, or given a prior, which is hard because the Potts normalising constant is intractable. From k-means starts, $beta = 2$–10 gives the best agreement between chains, and we present $beta = 10$.

#figure(
  image("report_figures/beta_sweep_exp1.png", width: 100%),
  caption: [Effect of $beta$ (Exp. 1; points: chains, line: median; dashed: critical $beta$ of the prior alone). The number of spot clusters is always at the cap; the number of gene clusters (random starts) varies between chains, not with $beta$; the spatial coherence increases with $beta$.],
) <fig:beta>

== What the best mode shows

Since the sampler cannot average over modes, we present the chain with the highest log-posterior found: Exp. 8, chain 1, at $beta = 10$ (the best of the 32 screened k-means starts). It uses 20 regions and 20 gene modules, has a spot VI loss of 0.16 and a gene VI loss of 0 within the chain, and 64% of neighbouring spots share a label. All uncertainty statements below are *within this mode*.

#figure(
  image("report_figures/map_b10_exp8.png", width: 80%),
  caption: [Spot clusters (regions) of the best chain at $beta = 10$ (relabelling estimate); $n$ = number of spots.],
) <fig:maps>

#figure(
  grid(
    columns: 2, gutter: 6pt,
    image("report_figures/map_b2_exp8.png"),
    image("report_figures/map_b33.png"),
  ),
  caption: [The same for the best chains at $beta = 2$ (left, Exp. 8 chain 1) and $beta = 33$ (right, Exp. 6 chain 4; $beta = 33$ was not screened). Larger $beta$ gives smoother regions; the large-scale organisation is the same.],
) <fig:maps2>

*Tissue regions* (@fig:maps). The section splits into two areas with a different texture. In the upper left, large nest-like areas (region 1, the largest with 11,145 spots, and region 2) are outlined by thin lines (region 16) and surrounded by continuous bands (regions 5 and 6). The lower right is a finer mosaic in which regions 4, 13, 14, 17 and 18 alternate at a small scale. The block means (below) show that the nests and the bands that surround them have opposite profiles. Structure at this scale is what the Potts prior and the co-clustering are meant to recover, and the map shows it clearly. The same large-scale layout appears in the best chains of Exp. 6. The modes differ mainly in how the finer regions are split, and the region numbers are arbitrary in each chain.

#figure(
  image("report_figures/block_means_b10_exp8.png", width: 82%),
  caption: [Posterior mean of the block means $mu_(r k)$ for the best chain at $beta = 10$ (rows: regions; columns: gene modules, ordered by size from 60 genes to 6). Red: over-expression, blue: under-expression relative to the spot's own average.],
) <fig:blocks>

*Gene modules* (@fig:blocks). The block means answer the question of the project directly: which modules are over- or under-expressed in which regions.

The regions are ordered along a gradient between two opposite profiles:
- At one end, regions 1, 2, 7, 8, 9, 13 and 20 are *over-expressed* on modules 13 and 18 ($mu$ 1.3–1.7 and 2.0–2.5) and *under-expressed* on modules 7, 15 and 17 ($mu$ from −1.1 to −2.0). Except for regions 7 and 13, they are also low on module 19 ($mu$ −0.6 to −1.2) and close to 0 on module 20 ($mu$ 0.1–0.7; 1.2–1.5 in regions 7 and 13).
- At the other end, regions 4, 5, 6, 10, 14 and 18 are strongly *over-expressed* on module 20 (6 genes, $mu$ from 2.5 to 4.5) and on module 19 (7 genes, $mu$ 1.4–2.6), and mildly on modules 7 and 8, the ones the first group is low on. They are low on module 9 ($mu$ −0.4 to −1.3).
- Regions 12, 16 and 17 lie in between: low on modules 15 and 17 like the first group, high on module 20 like the second.
- Regions 3, 11 and 15, and to a lesser extent 19, are close to 0 on almost every module except 18–20. These flat profiles are most likely spots with very few counts, as in the earlier runs: depth still shows here, but only in a few regions.
- Modules 11 and 18 are positive in almost every region. Their genes are highly expressed throughout the tissue, more than specific to a region; module 18 is still higher in the first group ($mu$ 2.0–2.5 against 1.2–2.0).

On the map, the nests of the upper left (regions 1 and 2) belong to the first profile, and the bands around them (regions 5 and 6) to the second. The fine mosaic of the lower right mixes the most extreme regions of the second profile (4, 14 and 18) with region 13 of the first.

The small modules (6–13 genes) are the most region-specific, as expected: they are the clearest molecular markers of a region. Connecting these modules to cell types would need the gene lists of each module and the histology of the section. We have not done this interpretation systematically.

== Model checks <sec:checks>

#figure(
  table(
    columns: (1fr, auto, auto, auto),
    align: (left, center, center, center),
    [Run (merged chains), $beta$ = 2 / 10 / 33], [Moran's $I$ data], [Moran's $I$ residuals], [within regions],
    [Final run (global centering)], [0.70], [0.30 / 0.31 / 0.33], [0.17 / 0.17 / 0.24],
    [Exp. 1 (per-spot, random)], [0.49], [0.31 / 0.31 / 0.32], [0.14 / 0.16 / 0.22],
    [Exp. 2 (per-spot, k-means)], [0.49], [0.30 / 0.30 / 0.30], [0.15 / 0.16 / 0.17],
    [Exp. 5 ($R = 30$, k-means)], [0.49], [0.30 / 0.30 / 0.30], [0.13 / 0.15 / 0.16],
    [Exp. 6 (k-means per chain)], [0.49], [0.30 / 0.30 / 0.30], [0.15 / 0.16 / 0.18],
    [Exp. 8 (best screened starts)], [0.49], [0.30 / 0.30 / –], [0.15 / 0.17 / –],
  ),
  caption: [Median Moran's $I$ of the genes on the data and on the residuals, overall and within the regions of the final partition.],
) <tab:checks>

*Residual spatial dependence.* The block structure lowers the median Moran's $I$ from 0.49 to about 0.30 (@tab:checks), and this residual is the same for every $beta$, start and $R$. Inside the regions, structured regions keep a Moran's $I$ of 0.2–0.3, while the flat, low-count regions (3, 11 and 15) keep almost none (@fig:resmoran). The better mode of Exp. 8, 99,000 log-units above Exp. 6 at $beta = 2$, leaves the same residual: a higher log-posterior is a better partition, not a better account of the spatial structure. The model captures the large-scale organisation but not the gradients inside a region. This is expected: within a block, the spots are exchangeable.

#figure(
  image("report_figures/residual_moran_b10_exp8.png", width: 100%),
  caption: [Moran's $I$ of the residuals of each gene within each region (best chain, $beta = 10$).],
) <fig:resmoran>

*Gaussian blocks.* Most blocks are close to normal (median excess kurtosis about 0.2–0.45, median skewness about 0.2), but around a fifth have $|"kurtosis"| > 1$ or $|"skewness"| > 1$. The QQ plots are step-shaped, because the values are logs of integer counts, and have a heavy tail due to the zeros. The Gaussian likelihood is a reasonable working approximation, not a faithful description of the data.

*Shrinkage.* The horseshoe had no visible effect. All shrinkage weights are ≤ 0.17, almost all about $10^(-6)$. Each block has $10^4$–$10^6$ observations, so the prior on $mu$ is overwhelmed. Shrinkage would matter with small blocks or a sparser parametrisation, not here.

*Posterior uncertainty.* Within a chain the posterior standard deviation of $mu_(r k)$ is about $10^(-3)$, and almost no 95% interval contains 0. This is the uncertainty *given the partition*, with hundreds of thousands of values per block. It hides the much larger uncertainty that appears as disagreement between chains.

// ---------------------------------------------------------------- 7
= What we learned

+ *The model answers the scientific question within a mode.* It finds spatially coherent regions and gene modules with clear over- and under-expression patterns (@fig:maps, @fig:blocks), and the Potts prior gives regions that follow the tissue architecture.
+ *The posterior has many modes, and single-site Gibbs explores only one.* This is the main result. Chains from the same start agree, chains from different starts never meet, and longer runs do not help. Diagnostics computed within one chain (flat traces, stable estimates) would call every chain converged. Only chains with *different* starts, together with the log-posterior, showed the problem. Good $hat(R)$ from chains that share a start measure four copies of one mode, not convergence.
+ *The start decides the result.* k-means starts lead to modes that are $10^5$–$10^6$ log-units better than random starts, mainly because random starts lose gene clusters and never recover them. A practical rule follows, and it worked (@sec:multistart): screen many k-means starts for about 1,000 iterations, rank them by log-posterior, and run only the best ones. The screening ranking held exactly over 6,000 iterations and gave the best modes we found. It chooses a better mode; it does not make the chains converge.
+ *Label switching was not the problem.* We spent time on relabelling, and it is needed to pool chains. But within a chain no labels ever swapped, for the same reason the chain cannot change mode.
+ *Preprocessing creates or removes structure.* Global centering let sequencing depth form clusters. Per-spot centering removed about a third of the apparent spatial autocorrelation and gave biologically more readable regions.
+ *The model always uses every cluster it has, and $beta$ is not identified by the fit.* $R$ and $beta$ are modelling choices that have to be justified (stability, interpretability), not outputs.
+ *The reported uncertainty is conditional.* Posterior intervals are tiny because the blocks are huge. The real uncertainty is between modes, and we can only describe it by comparing chains.

// ---------------------------------------------------------------- 8
= Limitations and next steps

- *Moves between modes.* The sampler can only converge with moves that change many labels at once: split-merge moves on clusters, or parallel tempering with chains at different temperatures. This is the most important extension.
- *Number of clusters.* A prior on $R$ and $K$ (for example a mixture of finite mixtures or a Dirichlet process on the gene labels) would let the data decide, with a penalty on extra clusters.
- *Likelihood.* A count model (Poisson or negative binomial with spot size factors, as in BISON) would handle zeros and depth directly, instead of through preprocessing. Spots with very few counts could also be filtered out before fitting.
- *Within-region dependence.* The residual Moran's $I$ of 0.2–0.3 inside regions suggests adding a spatial random effect within blocks.
- *Interpretation.* The gene lists of each module still need to be matched to known cell types and to the histology of the section.
- *Simulation study.* We generated toy datasets on a hexagonal grid (3 × 3 blocks, Gaussian and Cauchy noise) to test the code. A systematic study of recovery and mixing on synthetic data of increasing size would show how the problem scales.

// ---------------------------------------------------------------- refs
#heading(numbering: none)[References]
#set text(size: 9pt)
#set par(justify: false, hanging-indent: 1em)

Carvalho, C. M., Polson, N. G., & Scott, J. G. (2010). The horseshoe estimator for sparse signals. _Biometrika_, 97(2), 465–480.

Dahl, D. B., Johnson, D. J., & Müller, P. (2022). Search algorithms and loss functions for Bayesian clustering. _Journal of Computational and Graphical Statistics_, 31(4), 1189–1201.

Gelman, A., & Rubin, D. B. (1992). Inference from iterative simulation using multiple sequences. _Statistical Science_, 7(4), 457–472.

Hubert, L., & Arabie, P. (1985). Comparing partitions. _Journal of Classification_, 2, 193–218.

Makalic, E., & Schmidt, D. F. (2016). A simple sampler for the horseshoe estimator. _IEEE Signal Processing Letters_, 23(1), 179–182.

Moran, P. A. P. (1950). Notes on continuous stochastic phenomena. _Biometrika_, 37(1/2), 17–23.

Sottosanti, A., & Risso, D. (2023). Co-clustering of spatially resolved transcriptomic data. _The Annals of Applied Statistics_, 17(2), 1444.

Sottosanti, A., Denti, F., Galimberti, S., Risso, D., & Capitoli, G. (2025). Spatially informed nonnegative matrix trifactorization for coclustering mass spectrometry data. _Biometrical Journal_, 67(2), e70031.

Zhu, B., Cassese, A., Vannucci, M., Guindani, M., & Li, Q. (2025). BISON: bi-clustering of spatial omics data with feature selection. _Bioinformatics_, 41(9), btaf495.
