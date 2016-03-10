# Analyzing Cumulative Progression Data

The goal of this project is to design a general analysis stream for cumulative progression eye-movement data, adapting the cluster-mass permutation test proposed for ERP analysis by Maris and Oostenvelt (2007). At present, an the cluster mass algorithm in R is available for download, along with a sample analysis script and data set demonstrating how to use the algorithm. Future work on the project will aim to generalize the script, improve runtime, and provide information about generating cumulative progression data from DA1 files. Questions or comments are very welcome, and should be directed to sslogget@linguist.umass.edu

## Cumulative Progression Data
Cumulative progression is defined as the maximum number of characters to the right of some critical region a reader has fixated as a function of time. The measure is calculated by, for each trial:  

    1. Find the first fixation on the critical region (firstFix)
    2. Set the cumulative progression index to zero (cProg)
    3. At 10ms increments, find the position of the current fixation (currentFix)
    4. If currentFix-firstFix > cProg: cProg = currentFix-firstFix
  
As a consequence of this implementation, cumulative progression will always index the _maxiumum rightward distance_ traveled from the critical region. The end result is a fairly smooth progression curve as reader incrementally travels rightwards in the sentence, as in the sample plot below. 

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_rawGraph.png)

However, these individuated cumulative progression plots can be difficult to interpret, and it is often easier to reason in terms of pairwise differences between conditions, where deviation from zero represents facilitated, or inhibited progress through the sentence in one condition relative to another. For example, the figure below represents the difference between the matrix subject conditions from the graph above, indicating that, for ungrammatical sentences with a speech verb, a "+match" matrix subject facilitated progress relative to a "-match" matrix subject.

![](https://github.com/ssloggett/cumulative_progression/blob/master/cProg_differenceGraph.png)

The analysis stream developed in the project makes extensive use of this kind of difference logic, essentially testing for any deviation from zero for any pairwise contrast of interest.

## The Cluster Mass Permutation Test

## Using the scripts