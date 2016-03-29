# Analyzing Cumulative Progression Data

The goal of this project is to design a general analysis stream for cumulative progression eye-movement data (Kreiner, Sturt, & Garrod 2008; Cunnings & Sturt 2014), adapting the cluster-mass permutation test proposed by [Maris and Oostenveld (2007)](http://www.ncbi.nlm.nih.gov/pubmed/17517438) for analyzing ERP data. At present, an implementation the cluster mass algorithm in R is available for download, along with a sample analysis script and data set demonstrating how to use the algorithm. Future work on the project will aim to generalize this script, improve runtime, and provide information about generating cumulative progression data from a set of DA1 files. Questions or comments are very welcome, and should be directed to sslogget@linguist.umass.edu

## Cumulative Progression Data
Cumulative progression is defined as the maximum number of characters to the right of some critical region a reader has fixated as a function of time. The measure is calculated by, for each trial:  

    1. Find the position of the first fixation on the critical region (firstFix)
    2. Set the cumulative progression index to zero (cProg)
    3. At 10ms increments, find the position of the current fixation (currentFix)
    4. If currentFix-firstFix > cProg: cProg = currentFix-firstFix
  
As a consequence of this implementation, cumulative progression will always index the _maxiumum rightward distance_ traveled from the critical region in 10ms increments. The end result is a fairly smooth progression curve as a reader incrementally travels rightwards through the sentence, as in the sample plot below. 

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_rawGraph.png)

This plot depicts cumulative progression past a reflexive pronoun in a 2(_grammatical_)x2(_matrix subject_) experimental design, with each line representing a single condition. These individuated cumulative progression plots can be difficult to interpret, and it is often easier to reason in terms of pairwise differences between conditions, where deviation from zero represents facilitated/inhibited progress through the sentence in one condition relative to another. For example, the figure below represents the difference between the _matrix subject_ conditions in the graph above, indicating that, for ungrammatical sentences, a "+match" matrix subject facilitates progress past a reflexive relative to a "-match" matrix subject.

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_differenceGraph.png)

The analysis stream developed in this project makes extensive use of this kind of difference logic, essentially testing for deviation from zero for any pairwise contrast of interest--including differences of differences (i.e. interactions).

## The Cluster Mass Permutation Test
To test for significant differences between conditions in cumulative progression data, the cluster mass permutation test ([Maris and Oostenveld (2007)](http://www.ncbi.nlm.nih.gov/pubmed/17517438)) was implemented in R. This algorithm proceeds by, for each contrast (pairwise comparison) of interest:

    1. Averaging the data by some grouping factor (e.g. subjects or items), time point,
       and condition
    
    2. Performing a two-tailed, paired t-test for the contrast at each time point
    
    3. Identifying contiguous t-values which pass an alpha-threshold as a "cluster"
    
    4. Deriving a new test statistic for each cluster by taking the sum of the t-values
       in that cluster, and then identifying the largest cluster (largest derived test 
       statistic) for the contrast.
    
    5. Bootstrap sampling a distribution of derived test statistics under the null
       hypothesis:
        a. Take the the data in the largest cluster
        b. Permute the condition labels
        c. Calculate a new derived test statistic for the permuted cluster data
        d. Add the new statistic to the bootstrap sample and repeat
    
    6. Comparing the observed cluster statistics against this null hypothesis
       distribution to assess significance

Note that the algorithm only generates a bootstrap distribution for the largest derived test statistic (largest cluster) observed in a given contrast, and compares every cluster in the contrast against this distribution. This has the result of biasing the algorithm against effects which are smaller than the largest observed cluster.

The cluster mass algorithm is implemented in the file clusterMass.R, with individual functions corresponding to each of steps (1)-(5). For practical purposes, there is also a single function (progressionAnalysis(...)) which executes each piece of the algorithm and returns a summary of the cluster analyses, the bootstrapped test statistic distributions, and a list of plots. For details on the individual functions contained in clusterMass.R, see [this page](https://github.com/ssloggett/cumulative_progression/wiki/clusterMass.R). For a theoretical understanding of the cluster mass permutation test and its statistical properties, see [Maris and Oostenveld (2007)](http://www.ncbi.nlm.nih.gov/pubmed/17517438). The remainder of this section is devoted to a walkthrough of the wrapper-function which executes the cluster mass algorithm.

### progressionAnalysis(...)
As an attempt at streamlining the analysis process, the funciton progressionAnalysis acts as a wrapper function which executes all of the component pieces of the cluster mass permutation test for cumulative progression data. The only obligatory arguments are the raw cumulative progression data frame you wish to analyze, and a list of contrasts you are interested in testing. However, there are several other arguments which may be modified depending on the names of the columns in  your data, the grouping factor you wish to apply, and the size/type of effect you expect to observe. Below is a list of these arguments, and their default values.

#### Arguments:
    raw.data:    A cumulative progression data frame to be analyzed
    
    contrasts:   A list of named contrasts specifying the desired pairwise comparisons
    
    condCol:     The name of the column in the data containing the pairwise comparison
                 labels (defaults to 'cond')
    
    group:       The grouping factor to be collapsed across for analysis
                 (defaults to 'subj')
    
    makePlots:   Binary value indicating whether plots should be generated for each
                 contrast (defaults to'T')
    
    cutoff:      The alpha cutoff used in defining clusters (defaults to .9)
    
    minCluster:  The minimum cluster size for which a p-value should be computed
                 (defaults to 50ms)
    
    B:           The number of derived test statistics to be bootstrap sampled for each
                 contrast (defaults to 1000 samples)

Contrast coding is an issue dealt with below in the _Running an Analysis_ section, but some of the remaining arguments bear further explanation. The arguments _condCol_ and _group_ both reference column labels in the cumulative progression data frame. The _condCol_ argument should indicate the column corresponding to the condition labels used in your initial set of contrasts. Likewise, the _group_ argument should indicate which column contains the grouping factor over which you wish to collapse the data (usually, subjects or items).

The _makePlots_ argument only controls whether or not plots are printed for each contrast--the output of this function will always include a list with one plot per contrast.

The three arguments most likely to affect the outcome of your analysis are _cutoff_, _minCluster_, and _B_. The _cutoff_ argument sets the alpha-level used to identify clusters in step (3) of the algorithm. In general, higher alpha values are going to privilege large-amplitude effects, while lower alpha values will encourage the algorithm to identify low-amplitude effects spread over a larger time window. The default is set to .9, but lower values may be better for identifying smaller effects spread over longer durations. The _minCluster_ argument is an arbitrary limit on what you believe to be an effect of interest. Currently, the algorithm defaults to only considering effects which last at least 50ms, but in principle you might be interested in high-amplitude, punctuated effects, in which case it would be appropriate to reduce the _minCluster_ value and increase the _cutoff_ value. 

Finally, the _B_ argument controls how many bootstrap samples are generated for each derived test statistic distribution (step 6, above). The default is set to 1000 samples which, at least so far, has fairly consistently produced the same results for multiple ways of defining an interaction (see cProg_Analysis.R for an example of this). Lower values of _B_ will improve run time, but will also inflate your p-values, as randomly sampled outlying derived test-statistics will artificially influence the estimation of significance. Currently, the algorithm runs at approximately half an hour for 2500 bootstrap samples computed for 10 contrasts of interest. Adding samples seems to increase run time linearly, as 5000 bootstrap samples with the same contrasts took approximately 1 hour. 

#### Output:
This function returns a list with three elements: (1) a summary of the observed clusters, their associated derived test statistics, and the p-value as determined by a comparison with the bootstrap distribution of derived test statistics for the largest cluster in the contrast; (2) a data frame containing the bootstrap sampled distributions for each contrast; (3) a list containing the plots associated with each contrast. In these plots, the greyed portion represents the largest observed cluster, **but does not indicate significance**.

### Running an Analysis
The primary work on the user-end of this algorithm lies in defining the list of pairwise contrasts fed to the progressionAnalysis function. For a concrete implementation of this kind of analysis, see the [sample analysis provided here](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_Analysis.R). Contrasts should be a list of named pair-wise comparisons, and can be recursively defined. This means that the first few contrasts *must* refer to labels which already exist in a single column within the cumulative progression data frame, but subsequent, higher-order contrasts may refer to previously defined contrasts. 

To provide a concrete example, assume we're interested in the analyzing the cumulative progression data for the 2x2 experimental design seen in the graphs above, and want to assess both main effects and the interaction. Examples (1)-(4) below represent a full cross of the two factors _grammaticality_ and _matrix match_:

    1. [+Gram, +Match] John said that Steven embarrassed himself.
    2. [+Gram, -Match] Sue said that Steven embarrassed himself.
    3. [-Gram, +Match] John said that Mary embarrassed himself.
    4. [-Gram, -Match] Sue said that Mary embarrassed himself.

Furthermore, assume that the cumulative progression data has been factor-coded, such that the data structure looks similar to the following:

    subj  item  cond  time  value   gram   match
    --------------------------------------------
       1     1     1   630     33  +gram  +match
       1     1     1   330     20  +gram  +match
       1     2     2   240     11  +gram  -match
       1     2     2   560     23  +gram  -match
       1     3     3   400     18  -gram  +match
       1     3     3   310     14  -gram  +match
       1     4     4   250     13  -gram  -match
       1     4     4   210     12  -gram  -match

To test for main effects of _grammaticality_ and _matrix match_, we might define contrasts as seen below, making sure to indicate the appropriate condition column in the condCol argument of the progresionAnalysis function:

    gram.contrast = list('Grammaticality' = c('+gram', '-gram'))
    match.contrast = list('Matrix Match' = c('+match', '-match')

    subj.gram = progressionAnalysis(data, gram.contrast, condCol = 'gram')
    subj.match = progressionAnalysis(data, match.contrast, condCol = 'match')

In these contrasts, we test for effects by subtracting the second element of the contrast from the first. Thus, we get an effect of _grammaticality_ which represents _grammatical_-_ungrammatical_ (facilitation for grammatical sentences), and a main effect of _matrix match_ represented as _match_-_mismatch_ (facilitation for match sentences). Note that these contrasts must be separately defined and tested, as the necessary condition labels (+/-gram; +/-match, respectively) are found in different columns in the data. Moreover, the associated column names must be specified in the _condCol_ argument of the progressionAnalysis function. We can then test for an interaction using the contrast coding below:

    interaction.contrasts = list('+gram' = c(1,2),
                                 '-gram' = c(3,4),
                                 'interaction' = c('+gram','-gram'))
    
    subj.interaction = progressionAnalysis(data, interaction.contrasts)

This interaction contrast will indicate whether the effect of _match_ is greater on grammatical sentences than ungrammatical sentences, representing a difference of differences. Note that this interaction term must be defined *after* the basic contrasts of which it is composed. Finally, this interaction term could be differently defined within the same contrast to check that it remains constant, regardless of which the individual pairwise comparisons are used to compute it:

    interaction.contrasts = list('+gram' = c(1,2),
                                 '-gram' = c(3,4),
                                 'interaction1' = c('+gram','-gram'),
                                 '+match' = c(1,3),
                                 '-match' = c(2,4),
                                 'interaction2' = c('+match', '-match'))
    
    subj.interaction = progressionAnalysis(data, interaction.contrasts)

While the two interaction terms may be defined on the basis of different initial main effects (_gram_ vs. _match_), the final result should be identical for the two terms. That is, the derived test statistics for _interaction1_ and _interaction2_ should be identical, and the p-values should be analogous (though subject to minor fluctuation due to noise in the different bootstrap samples). This interaction analysis is implemented in the [cProgAnalysis.R](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_Analysis.R) script, and the output of the progressionAnalysis function is given below.

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_sampleAnalysis.png)

Inspecting the graphs, we see a small, punctuated effect of _match_ on grammatical sentences, corresponding to inhibited progress through the sentence when the matrix subject matched the gender of the embedded reflexive. The influence of _match_ was substantially different for ungrammatical sentences, where the effect occurs in the opposite direction, over a longer, and later, time period. This indicates that, for  ungrammatical sentences, a gender-matched subject facilitated reading progression at some delay after encountering the reflexive pronoun.

Looking at a different main effect, we see largely similar effects of grammaticality on +_match_ and -_match_ sentences. In both sentence types, grammatical reflexives facilitated progression until ~2000ms. However, after this point, facilitation drops rapidly for +_match_ sentences, while it declines much more slowly for -_match_ sentences. Overall, this likely indicates that ungrammatical reflexives inhibit progression, but do so for longer when the matrix subject also mismatches the gender of the reflexive.

Finally, comparing the two ways of calculating the interaction term, we see exactly the same effect: a large decrease in relative character progression beginning ~2000ms after the first fixation on the reflexive. This indicates that the manipulation of _match_ had a much smaller effect on grammatical sentences than on ungrammatical sentences in this time window (or, conversely, that the effect of grammaticality was much smaller for +_match_ sentences than for -_match_ sentences). 

These impressionistic findings are corroborated by the comparison of the various clusters to the bootstrap samples generated by the cluster mass algorithm, a summary of which is given in the table below:

     Contrast      Start   End  Test Statistic  p-value 
    ---------------------------------------------------
     +gram          1000  1060          -10.62    0.123 
                    1080  1160          -14.35    0.069
    ---------------------------------------------------
     -gram          1880  3900          510.65    0.002 
    ---------------------------------------------------
     +match          250  4000         1239.71   <.0001
    ---------------------------------------------------
     -match          250  4000         1709.14   <.0001
    ---------------------------------------------------
     interaction1    760   820          -10.46    0.477
                     900  1020          -19.54    0.456
                    1090  1170          -14.35    0.469
                    1550  1790          -36.72    0.412
                    1900  1970          -11.41    0.475
                    2010  4000         -482.80    0.010
    ---------------------------------------------------
     interaction2    760   820          -10.46    0.456
                     900  1020          -19.54    0.439
                    1090  1170          -14.35    0.446
                    1550  1790          -36.72    0.404
                    1900  1970          -11.41    0.453
                    2010  4000         -482.80    0.013

Recall that all clusters are compared against the bootstrap distribution of the largest test statistic for the contrast, biasing the algorithm against finding smaller effects. The results of the cluster mass permutation test show that there was a trending effect of _match_ on grammatical sentences, and a significant effect on ungrammatical sentences from 1880-3900ms. Both kinds of _match_ sentences showed sizable effects of grammaticality beginning at 250ms, and continuing to the end of the measured time window (4000ms). Notably, the largest clusters identified for the interaction terms were identical, regardless of which pairwise comparisons were computed first. Note that the smaller clusters did not approach significance, but the largest (2010-4000ms; _ts_=-482.80) reached significance at the _p_<.05 level despite the derived test statistic being tested against independent bootstrap samples. This interaction term confirms the interpretation assigned to the graphs: a matrix subject which matched the reflexive's gender facilitated progression past an ungrammatical reflexive, but had a much smaller (or absent) effect on grammatical sentences.