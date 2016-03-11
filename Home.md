# Analyzing Cumulative Progression Data

The goal of this project is to design a general analysis stream for cumulative progression eye-movement data, adapting the cluster-mass permutation test proposed for ERP analysis by Maris and Oostenvelt (2007). At present, an implementation the cluster mass algorithm in R is available for download, along with a sample analysis script and data set demonstrating how to use the algorithm. Future work on the project will aim to generalize the script, improve runtime, and provide information about generating cumulative progression data from DA1 files. Questions or comments are very welcome, and should be directed to sslogget@linguist.umass.edu

## Cumulative Progression Data
Cumulative progression is defined as the maximum number of characters to the right of some critical region a reader has fixated as a function of time. The measure is calculated by, for each trial:  

    1. Find the character position of the first fixation on the critical region (firstFix)
    2. Set the cumulative progression index to zero (cProg)
    3. At 10ms increments, find the character position of the current fixation (currentFix)
    4. If currentFix-firstFix > cProg: cProg = currentFix-firstFix
  
As a consequence of this implementation, cumulative progression will always index the _maxiumum rightward distance_ traveled from the critical region. The end result is a fairly smooth progression curve as reader incrementally travels rightwards in the sentence, as in the sample plot below. 

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_rawGraph.png)

However, these individuated cumulative progression plots can be difficult to interpret, and it is often easier to reason in terms of pairwise differences between conditions, where deviation from zero represents facilitated, or inhibited progress through the sentence in one condition relative to another. For example, the figure below represents the difference between the matrix subject conditions from the graph above, indicating that, for ungrammatical sentences, a "+match" matrix subject facilitated progress relative to a "-match" matrix subject.

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_differenceGraph.png)

The analysis stream developed in this project makes extensive use of this kind of difference logic, essentially testing for any deviation from zero for any pairwise contrast of interest.

## The Cluster Mass Permutation Test
To test for significant differences between conditions in cumulative progression data, we implemented the cluster mass permutation test (Maris & Oostenvelt 2007) in R. The algorithm proceeds by, for each contrast (pairwise comparison) of interest:

    1. Averaging the data by some grouping factor (e.g. subjects or items), time point, and condition
    2. Performing a two-tailed, paired t-test for the contrast at each time point
    3. Identifying contiguous t-values which pass an alpha-threshold as a "cluster"
    4. Deriving a new test statistic for the cluster by taking the sum of the t-values in the cluster
    5. Identifying the largest cluster (largest derived test statistic) for the contrast
    6. Bootstrap sampling a distribution of derived test statistics under the null hypothesis:
        a. Take the the data in the largest cluster
        b. Permute the condition labels 
        c. Calculate a new derived test statistic for the permuted cluster data
        d. Add the new statistic to the bootstrap sample and repeat
    7. Comparing the observed cluster statistics against this null hypothesis distribution to assess significance

The file clusterMass.R implements this algorithm, with individual functions corresponding to steps (1)-(6), (though steps (4) and (5) are collapsed into a single function). For practical purposes, there is also a single function (progressionAnalysis(...)) which executes each piece of the algorithm and returns a summary of the cluster analyses, the bootstrapped test statistic distributions, and a list of plots. For details on the individual functions contained in clusterMass.R, see [this page](https://github.com/ssloggett/cumulative_progression/wiki/clusterMass.R). For a theoretical understanding of the cluster mass permutation test and its statistical properties, see Maris and Oostenvelt (2007). The remainder of this section is devoted to a walkthrough of the wrapper-function which executes the cluster mass algorithm.

### progressionAnalysis(...)
This is a wrapper function which executes all of the component pieces of the cluster mass permutation test for cumulative progression data.
#### Arguments:
    1. raw.data: a cumulative progression data frame to be analyzed  
    2. contrasts: a list of named contrasts specifying the desired pairwise comparisons
    3. condCol: the name of the column in the data containing the pairwise comparison labels (defaults to 'cond')  
    4. group: the grouping factor to be collapsed across for analysis (defaults to 'subj')  
    5. makePlots: binary value indicating whether plots should be generated for each contrast (defaults to'T')  
    6. cutoff: the alpha cutoff used in defining clusters (defaults to .9)  
    7. minCluster: the minimum cluster size for which a p-value should be computed (defaults to 50ms)  
    8. B: the number of derived test statistics to be bootstrap sampled for each contrast (defaults to 1000 samples)  

Contrast coding is an issue dealt with below in the _Defining Contrasts_ section, but some of the remaining arguments bear further explanation. The arguments _condCol_ and _group_ both reference column labels in the cumulative progression data frame. The _condCol_ argument should indicate the column corresponding to the condition labels used in your initial set of contrasts. Likewise, the _group_ argument should indicate which column contains the grouping factor over which you wish to collapse the data (usually, subjects or items).

The _makePlots_ argument only controls whether or not plots are printed for each contrast--the output of this function will always include a list with one plot per contrast.

The three arguments most likely to affect the outcome of your analysis are _cutoff_, _minCluster_, and _B_. The _cutoff_ argument sets the alpha-level used to identify clusters in step (3) of the algorithm. In general, higher alpha values are going to privilege large-amplitude effects, while lower alpha values will encourage the algorithm to identify low-amplitude effects spread over a larger time window. The default is set to .9, but in practice I have found .8 to be better at identifying smaller effects over longer durations. The _minCluster_ argument is an arbitrary limit on what you believe to be an effect of interest. Currently, the algorithm defaults to only considering effects which last at least 50ms, but in principle you might be interested in high-amplitude, punctuated effects, in which case it would be appropriate to reduce the _minCluster_ value and increase the _cutoff_ value. 

Finally, the _B_ argument controls how many bootstrap samples are generated for each derived test statistic distribution (step 6, above). The default is set to 1000 samples which, at least so far, has fairly consistently produced the same results for multiple ways of defining an interaction (see cProgAnalysis.R for an example of this). Lower values of _B_ will improve run time, but will also inflate our p-values, as randomly sampled outlying derived test-statistics will artificially influence the estimation significance. Currently, the algorithm runs at approximately half an hour for 2500 bootstrap samples computed for 10 contrasts of interest. Adding samples seems to increase run time linearly, as 5000 bootstrap samples with the same contrasts took approximately 1 hour. 

#### Output:
This function returns a list with three elements: (1) a summary of the observed clusters, their associated derived test statistics, and the p-value as determined by a comparison with the bootstrap distribution of derived test statistics for the largest cluster in the contrast; (2) a data frame containing the bootstrap sampled distributions for each contrast; (3) a list containing the plots associated with each contrast. In these plots, the greyed portion represents the largest observed cluster, **but does not indicate significance**.

## Using the script