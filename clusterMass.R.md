### progressionAnalysis(...)
This is a wrapper function which executes all of the component pieces of the cumulative progression algorithm.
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

The three arguments most likely to affect the outcome of your analysis are _cutoff_, _minCluster_, and _B_. The _cutoff_ argument sets the alpha-level used to identify clusters in step (3) of the algorithm. In general, higher alpha values are going to privilege large-amplitude effects, while lower alpha values will encourage the algorithm to identify low-amplitude effects spread over a larger time window. The default is set to .9, but in practice I have found .8 to be better at identifying smaller effects over longer durations. The _minCluster_ effect is an arbitrary limit on what you believe to be an effect of interest. Currently, the algorithm defaults to only considering effects which last at least 50ms, but in principle you might be interested in high-amplitude, punctuated effects, in which case it would be more appropriate to reduce the _minCluster_ value and increase the _cutoff_ value. Finally, the _B_ argument controls how many bootstrap samples are generated for each derived test statistic distribution (step 6, above). The default is set to 1000 samples which, at least so far, has fairly consistently produced the same results for multiple ways of defining an interaction (see cProgAnalysis.R for an example of this). Lower values of _B_ will improve run time, but will also inflate our p-values, as randomly sampled outlying derived test-statistics will artificially influence the estimation significance. Currently, the algorithm runs at approximately half an hour for 2500 bootstrap samples computed for 10 contrasts of interest. Adding samples seems to increase run time linearly, as 5000 bootstrap samples with the same contrasts took approximately 1 hour. 

#### Output:
This function returns a list with three elements: (1) a summary of the observed clusters, their associated derived test statistics, and the p-value as determined by a comparison with the bootstrap distribution of derived test statistics for the largest cluster in the contrast; (2) a data frame containing the bootstrap sampled distributions for each contrast; (3) a list containing the plots associated with each contrast. In these plots, the greyed portion represents the largest observed cluster, **but does not indicate significance**.

### getGroupMeans(...)
