# 14 How the Maths Works

This page gives the formulas behind the other pages. You do not need it
to use AutoGating.

## Notation

| Symbol | Meaning |
|----|----|
| x_1, \dots, x_N | Values of the parent cells on one channel, on the display scale from 0 to 1 |
| T | A threshold |
| m | Peak of the negative population |
| f | Tail fraction, 0.0001 by default |
| z_q | The q quantile of the standard normal distribution |
| \mu_k, \sigma_k, \pi_k | Mean, standard deviation and share of population k in a mixture |
| n\_{ij}, d\_{ij} | Events of population i in sample j, and of its parent |
| y\_{ij} | Log2 odds of population i in sample j |

## 1. The display scale

Thresholds are calculated on the logicle scale (Parks et al. 2006), the
scale of most flow cytometry software. A raw value S and its place x on
the axis are linked by

S(x) = a\\,e^{bx} - c\\,e^{-dx} + g .

The four parameters that define a, b, c, d, g are T (the top of the
scale, not a threshold here), W (width of the linear part around zero),
M (width of the whole axis in decades) and A (additional negative
decades). The scale is close to linear near zero and close to
logarithmic far above it. On it, the negative population is roughly
symmetric, which the tail methods below rely on.

Each transform is divided by its length, so that the axis runs from 0
to 1. A tail fraction or a drift limit then means the same on every
channel.

## 2. The negative peak

The density is estimated with a Gaussian kernel on 512 points, with
bandwidth

h = s\\,N^{-1/5},

where s is the standard deviation. This is Scott’s rule. Above 20,000
events the values are binned and the density is calculated with a
Fourier transform.

m is the highest peak in the lower half of the range, if it reaches 5%
of the highest peak overall. Otherwise the highest peak is used.

## 3. Tail thresholds

**Tail.** The cells below m are mirrored about it. If Q\_{2f} is the 2f
quantile of the cells below m, then

T\_\text{tail} = 2m - Q\_{2f}.

The factor 2 is there because those cells are half of the negatives.

**Robust tail.** At f = 0.0001 the quantile above rests on a few cells.
The robust tail uses all cells below m. Their distances m - x would
follow a half-normal distribution if the negatives were normal. The
observed quantiles, between 2% and 50%, are fitted by a line through the
origin against the quantiles of the half-normal distribution. Its slope
s is the spread of the negatives. The fit is an M-estimate with bisquare
weights (Beaton and Tukey 1974; Venables and Ripley 2002), so outliers
have little influence. Then

T\_\text{robust} = m + z\_{1-f}\\, s .

At f = 0.0001, z\_{1-f} = 3.72.

**Positive tail.** The same calculation on -x. It gives the lower edge
of a positive population.

## 4. Mixtures

The cells are modelled as a sum of K normal populations with their own
spreads:

p(x) = \sum\_{k=1}^{K} \pi_k\\, \phi(x; \mu_k, \sigma_k).

The parameters are found with the expectation-maximisation (EM)
algorithm (Dempster et al. 1977), started from a k-means clustering. The
threshold is the point between two neighbouring means where a cell is
equally likely to belong to either:

\pi_1\\, \phi(T; \mu_1, \sigma_1) = \pi_2\\, \phi(T; \mu_2, \sigma_2).

With K = 3 there are two such points, and `mixture.cut` chooses one of
them. Where the number of populations is not known, as on scatter, it is
chosen with the Bayesian information criterion (Schwarz 1978):

\text{BIC} = -2\ln L + (3K - 1)\ln N .

## 5. Blend

The separation of the two populations is measured by Ashman’s D (Ashman
et al. 1994):

D = \frac{\sqrt{2}\\,\|\mu_1 - \mu_2\|}{\sqrt{\sigma_1^2 + \sigma_2^2}}
.

A smooth weight goes from 0 (tail) to 1 (mixture) as D grows:

w = \frac{1}{1 + e^{-(D - 1.25)/0.25}}, \qquad T\_\text{blend} =
w\\,T\_\text{mixture} + (1-w)\\,T\_\text{robust}.

If either population holds less than 5% of the cells, w = 0.

## 6. Density minimum and Otsu

`kde_min` is the lowest density between the two highest peaks. With one
peak it is a tail threshold at f = 0.01. `otsu` divides a histogram of
256 bins at the point that makes the variance between the two parts
largest (Otsu 1979):

T\_\text{Otsu} = \arg\max_t\\; \pi_1(t)\\,\pi_2(t)\\,\big(\bar x_1(t) -
\bar x_2(t)\big)^2 .

## 7. Sloped thresholds

In unmixed data the spread of one dye grows with the brightness of
another (Roederer 2001). A sloped threshold follows this. The negatives
are cut into slices along the second marker, the upper edge of the
negatives is calculated in each slice, and a line is fitted through the
edges. The line is then moved so that it crosses the straight threshold
at the median of the negatives. It is not allowed to fall towards the
bright end.

In a gate on two markers, the default is to calculate the threshold
separately on the cells negative and positive for the other marker, and
to join the two. Where one of the sides shows no negative cells the
threshold stays straight.

## 8. Thresholds from a larger population

A tail threshold on few cells is unreliable. Below 1,000 events it is
calculated on a population further up, if the peaks of the two lie at
the same place.

A second case is a marker that nearly all cells of the parent carry,
such as CD127 on CD4 T cells. If less than 25% of the cells lie below
the threshold, a sloped threshold is fitted on all leukocytes and
followed down the hierarchy. At each level it is pulled towards the edge
of the negatives there, by the share of the negatives that this level
adds. It replaces the gate’s own threshold only if no more cells lie on
it, and if no separate population lies between the two.

A third case is a population that varies much between donors. A gate
with one marker on MAIT cells takes its threshold from the conventional
CD4 T cells, whatever the number of MAIT cells: a copy of the gate for
the same marker, or a threshold calculated on those cells. Without them
in the model, the population above the MAIT cells is used. Thresholds
that already come from a larger population stay as they are.

## 9. Positive, bimodal or nearly negative

A method chosen from the expected expression is checked against the
cells. Let m and s be the peak and the spread of the population’s lower
side (sections 2 and 3), m_0 and s_0 those of the anchor, z zero on the
display scale, \tilde s the median of s_0 over all markers of the model,
and T the threshold of a mixture with two components.

- **Shift:** (m - m_0)/s_0. At 3 or more, most cells are positive.
- **Mirrored share:** the number of cells below 2m - T divided by the
  number above T. Negatives are symmetric about m, so this estimates the
  share of negative cells among those above T. At 0.5 or less there are
  two populations.
- **Height:** (m - z)/\tilde s. At 3 or more, most cells are positive.
  Between 2 and 3 the expected method is kept. This is used only on
  scales that extend below zero.

They are applied in this order. Everything else counts as nearly
negative and gets the robust tail, or the lowest density between m and a
further peak if that lies below the tail. An expected mixture is kept if
the mirrored share at m + 2s is at most 0.5. If a gate keeps only one
side of its other marker, the measures are repeated on the cells on that
side, and the expected method is kept unless these are nearly negative
as well, with a mirrored share at m + 2s above 0.5. A mostly positive
population takes the robust tail of the anchor, or z +
\Phi^{-1}(1-f)\\,\tilde s if that is lower, because the anchor may have
no negatives either. If up to 25% of its cells form a brighter group
beyond a dip, the expected method is kept.

A test for more than one peak, such as Hartigan’s dip test, is not used.
It finds one peak in most stained populations, whether or not they
contain a small or dim positive group.

## 10. Backgating

A population is defined by several markers. Leave out the marker of one
gate, and the others still find the population, now on both sides of
that gate. If more than 3% of it lies beyond the threshold, the
threshold is moved to the far edge of the population. That is the first
of these:

- the lowest point before the density rises again,
- the point where the density has fallen to 3% of the peak,
- three times the spread from the peak.

When several populations pull at one threshold, it goes where the mean
fraction lost is smallest. Each population counts the same, whatever its
size. A threshold that would have to move by 0.3 of the axis or more
goes back to where it was, because so large a move mostly means another
cell type. The viability and CD45 gates move by at most 0.15. Checking
and training are repeated up to four times. The shift is stored in the
model and is added to whatever threshold is calculated in the next data
set.

Only gates made from population names are treated in this way. Converted
and drawn gates are not.

## 11. The cells and singlet gates

**Cells.** For each landmark population the density on forward and side
scatter is calculated, and the contour that holds 95% of its cells. The
gate is the convex hull of the contours.

**Single cells.** Width and height scale together for single cells, so r
= \log\_{10}(H/A) is almost constant. The band runs 3 standard
deviations on either side of the main value of r. `singlets_mixture`
fits several populations to r, and keeps those that are single cells of
another size.

**Plasmablasts.** Human plasmablasts are few and lie as a cloud on CD27
and CD38. A two-dimensional mixture is fitted to the CD27+ B cells, and
the ellipse that holds 95% of the plasmablast component is the gate. It
is used only if at least 40% of the cells inside belong to that
component, and if the cloud is less dense at its lower edge than at its
centre. Otherwise two thresholds are used.

## 12. Stability

The donors are divided at random into two halves. A gate calculated on
each half selects the cells A and B out of the same events. The overlap
is

F = \frac{2\\,\|A \cap B\|}{\|A\| + \|B\|} .

It is calculated for the cells above the threshold and for those below,
and the lower value counts. A gate is flagged as unstable if F \< 0.5 in
any division.

## 13. Comparing groups

**The value tested.** A percentage cannot go below 0 or above 100, and
its variation depends on its size. The log2 odds avoid both:

y\_{ij} = \log_2 \frac{n\_{ij} + p\_{ij}}{d\_{ij} - n\_{ij} + p\_{ij}},
\qquad p\_{ij} = \frac{0.5\\, d\_{ij}}{\bar d_i}.

The small number p\_{ij} keeps 0% and 100% finite. It is the same share
of the parent in every sample, so that a difference in the size of the
parent does not look like a difference in percentage.

**The model.** For each population a linear model is fitted with limma
(Ritchie et al. 2015):

y\_{ij} = \beta\_{i0} + \beta\_{i1}\\,\text{group}\_j +
\text{covariates}\_j + \varepsilon\_{ij}.

With few samples, the residual variance s_i^2 of one population is
uncertain. It is therefore drawn towards the typical variance s_0^2 of
all populations (Smyth 2004):

\tilde s_i^2 = \frac{\nu_0 s_0^2 + \nu_i s_i^2}{\nu_0 + \nu_i}, \qquad
\tilde t_i = \frac{\hat\beta\_{i1}}{\tilde s_i \sqrt{v_i}},

where \nu_i are the degrees of freedom of the population, \nu_0 those of
the prior, and v_i depends on the design.

**A minimum difference.** The hypothesis tested is \|\beta\_{i1}\| \le
\tau, with \tau = 0.5 for percentages and 0.03 for medians (TREAT,
McCarthy and Smyth 2009).

**Repeated samples.** If people have samples in more than one group, a
term for each person enters the model. If each person belongs to one
group, the correlation between samples of one person is estimated and
used in the fit (Smyth, Michaud and Scott 2005).

**Many tests.** The false discovery rate is controlled after Benjamini
and Hochberg (1995) over all populations and comparisons. For markers,
the p-values of one population are first combined with Simes’ method
(1986),

p\_\text{population} = \min_k \frac{K\\,p\_{(k)}}{k},

with p\_{(1)} \le \dots \le p\_{(K)}. Only populations that pass this
are opened, and their markers are tested at a level reduced by the share
of populations that passed (Benjamini and Bogomolov 2014).

**Counts.** Numbers of cells are tested either as log2 odds within the
reference population, or with a negative binomial model and the
quasi-likelihood test of edgeR, with the reference as offset (Robinson
et al. 2010; Lun et al. 2016).

**ANOVA and explained variation.** Each variable is tested with a
moderated F test of Type II form: it is added to a model of the other
variables, and the residual variance of each feature is moderated as
above. The shares come from variance components estimated by restricted
maximum likelihood, as in variancePartition (Hoffman and Schadt 2016).
The variation between people is tested with the likelihood ratio of
Stram and Lee (1994).

## 14. Trends

The curve is a natural cubic spline with 2 degrees of freedom, straight
beyond the 5th and 95th percentiles of the variable. This keeps a single
sample at the end from bending it. Its columns are tested together with
a moderated F test, and a straight line with a moderated t test. Each is
held at half of the false discovery rate. The partial R^2 is the share
of the variation left by the other terms that the variable explains:

R^2\_\text{partial} = \frac{\text{RSS}\_\text{without} -
\text{RSS}\_\text{with}}{\text{RSS}\_\text{without}} .

Curves are grouped by shape with Ward clustering after scaling each to
mean 0 and standard deviation 1. The number of groups is the largest
that is found again in random subsets of 80% of the samples, with a mean
adjusted Rand index (Hubert and Arabie 1985) of at least 0.75.

## 15. Flow set enrichment

**Ranking.** Each feature i gets the score r_i =
\text{sign}(\hat\beta_i)\\,(-\log\_{10} p_i). Features that the library
expects to fall are multiplied by -1. The features are sorted by r_i.

**Running sum.** For a state S with n_S features out of G (Subramanian
et al. 2005):

ES(i) = \sum\_{\substack{j \le i \\\\ j \in S}} \frac{\|r_j\|}{\sum\_{k
\in S} \|r_k\|} \\;-\\; \sum\_{\substack{j \le i \\\\ j \notin S}}
\frac{1}{G - n_S}.

The enrichment score ES is the largest deviation from zero. NES is ES
divided by the mean of the shuffled scores of the same sign.

**Shuffling.** The group labels are shuffled 2,000 times and everything
is calculated again. This keeps the correlation between features. With
covariates or pairs, the residuals of the model without the groups are
shuffled (Freedman and Lane 1983). With b of B shuffled scores at least
as extreme,

p = \frac{1 + b}{1 + B},

which is never zero (Phipson and Smyth 2010).

**Two further tests.** The *self-contained* test takes the mean signed t
of the state’s features and shuffles as above. It asks if they change at
all. The *competitive* test, CAMERA (Wu and Smyth 2012), asks if they
change more than the rest. It allows for the mean correlation \bar\rho
between them, which inflates the variance of the mean by

1 + (n_S - 1)\\,\bar\rho .

## 16. Coherence

Each feature is regressed on the covariates within a group. For a state
with features S and expected directions e_i = \pm 1, coherence is the
mean signed rank correlation over the pairs that count:

C = \frac{1}{\|P\|} \sum\_{(i,k) \in P} e_i\\, e_k\\, \rho(i, k).

P leaves out pairs that must be correlated because of the gating
hierarchy, such as two parts of one parent. The interval comes from
resampling the people 1,000 times. Two groups are compared by shuffling
the labels at least 2,000 times.

The reliability of a feature is the share of its variation between
people that is not counting noise:

\text{reliability} = 1 - \frac{\text{variance expected from
counting}}{\text{variance observed}} .

In the network, the score of a state in a sample is the mean of its
signed, standardised residuals. Correlations of two groups are compared
after Fisher’s transformation z = \operatorname{arctanh}\rho.

## 17. Prediction

**Lasso.** Logistic regression that minimises the log-likelihood loss
plus \lambda \sum_i \|\beta_i\|, which sets most weights to zero.
\lambda is chosen in an inner cross-validation. The immune age uses the
elastic net (Zou and Hastie 2005), whose penalty mixes \|\beta_i\| with
\beta_i^2.

**Random forest.** The mean vote of 300 decision trees (Breiman 2001),
each grown on a random sample of the samples and features.

Every step that looks at the outcome is repeated inside each training
set. A model tested on samples that helped to choose its features would
look better than it is.

## References

See [Acknowledgements and
References](https://drcytometer.github.io/AutoGating/articles/15_Acknowledgements_and_references.md)
for the full list.
