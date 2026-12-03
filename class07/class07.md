# Class 7: Machine Learning 1
Xinxin Zhang A18121432

## Background

Today we will explore some core machine learning methods that are very
popular in bioinformatics. These include **clustering** and
**dimensionality reduction**.

## K-means

The main function in “base R” for K-means clustering is called
`kmeans()`

Before we go too deep let’s make up some “simple” data that we can
cluster and know if we are getting good results or not.

``` r
rnorm(10)
```

     [1] -1.1482429 -0.2633135  1.2861170 -0.4465341  0.6087918  0.7366994
     [7]  0.8411190  1.9386703  0.7406387  0.5952517

``` r
hist(rnorm(100000))
```

![](class07_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at +3 and a second set with a mean of +3

``` r
tmp <- c(rnorm(30, mean=-3), rnorm(30, mean=+3))
x<-cbind(x=tmp, y=rev(tmp))
x
```

                  x         y
     [1,] -1.682340  2.413475
     [2,] -3.845862  2.563105
     [3,] -2.526763  2.589015
     [4,] -2.680825  1.296807
     [5,] -3.958428  3.668443
     [6,] -3.568367  3.199605
     [7,] -3.851467  3.216661
     [8,] -2.331732  3.224908
     [9,] -2.876129  1.894592
    [10,] -4.497364  1.656430
    [11,] -3.720125  2.137469
    [12,] -3.063465  4.372009
    [13,] -2.537468  2.391165
    [14,] -2.206480  2.908575
    [15,] -3.464887  2.752241
    [16,] -0.670741  3.244285
    [17,] -3.178442  2.531663
    [18,] -2.469135  3.812547
    [19,] -2.544823  2.666285
    [20,] -1.986364  4.571252
    [21,] -4.973071  2.563894
    [22,] -4.029503  2.453892
    [23,] -1.697562  1.960448
    [24,] -2.401088  3.829256
    [25,] -3.666044  2.300249
    [26,] -3.644436  1.179756
    [27,] -2.255594  2.708073
    [28,] -1.351970  3.840555
    [29,] -2.252897  3.006728
    [30,] -2.658794  3.058920
    [31,]  3.058920 -2.658794
    [32,]  3.006728 -2.252897
    [33,]  3.840555 -1.351970
    [34,]  2.708073 -2.255594
    [35,]  1.179756 -3.644436
    [36,]  2.300249 -3.666044
    [37,]  3.829256 -2.401088
    [38,]  1.960448 -1.697562
    [39,]  2.453892 -4.029503
    [40,]  2.563894 -4.973071
    [41,]  4.571252 -1.986364
    [42,]  2.666285 -2.544823
    [43,]  3.812547 -2.469135
    [44,]  2.531663 -3.178442
    [45,]  3.244285 -0.670741
    [46,]  2.752241 -3.464887
    [47,]  2.908575 -2.206480
    [48,]  2.391165 -2.537468
    [49,]  4.372009 -3.063465
    [50,]  2.137469 -3.720125
    [51,]  1.656430 -4.497364
    [52,]  1.894592 -2.876129
    [53,]  3.224908 -2.331732
    [54,]  3.216661 -3.851467
    [55,]  3.199605 -3.568367
    [56,]  3.668443 -3.958428
    [57,]  1.296807 -2.680825
    [58,]  2.589015 -2.526763
    [59,]  2.563105 -3.845862
    [60,]  2.413475 -1.682340

``` r
plot(x)
```

![](class07_files/figure-commonmark/unnamed-chunk-3-1.png)

Now try `kmeans()` on this input data `x`

``` r
k<-kmeans(x, centers=2)
```

To get to the results we can use `k$size` etc, to get access each
component result:

> Q. How many points are in each cluster?

``` r
k$size
```

    [1] 30 30

> Q. What “component” of your results object details cluster membership?

``` r
k$cluster
```

     [1] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 1 1 1 1 1 1 1 1
    [39] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1

> Q. What “component” of your results object details cluster centers?

``` r
k$centers
```

              x         y
    1  2.800410 -2.886406
    2 -2.886406  2.800410

> Q. Make a results figure of our data with points colored by cluster
> along with cluster centers?

``` r
plot(x, col=k$cluster)
points(k$centers, col="blue", pch=15)
```

![](class07_files/figure-commonmark/unnamed-chunk-8-1.png)

> Q. Run kmeans again and cluster into 4 clusters producing a results
> figure with points colored by cluster and showing the cluster centers.

``` r
k4<-kmeans(x, centers=4)
plot(x, col=k4$cluster)
points(k4$centers, col="blue", pch=15)
```

![](class07_files/figure-commonmark/unnamed-chunk-9-1.png)

> **N.B** You need to tell K-means the number of clusters (i.e. set
> `centers=2`)!!

One approach is to try different values for `centers` and then pick the
best one:

``` r
ans <- NULL

for(i in 1:10){
  #cat(i, "\n")
  km <- kmeans(x, centers=i)
  ans<- c(ans, km$tot.withinss)
}
```

``` r
plot(ans, typ="o", xlab="Number of clusters", ylab="Total sum of Squares Distance")
```

![](class07_files/figure-commonmark/unnamed-chunk-11-1.png)

## Hierarcical Clustering

The main function in “base” R for is Hierarchical Clustering is called
`hclust()`

This function does not take your “raw” data for clustering. You must
first build a “distance matrix” from your data and pass this as input
for `hclust()`.

``` r
d<- dist(x)
hc<- hclust(d)
hc
```

    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
plot(hc)
abline(h=8, col="red")
```

![](class07_files/figure-commonmark/unnamed-chunk-13-1.png)

Once we have our `hclust` object (our “tree” or “cluster dendrogram”) we
can “cut” the tree to reveal the clustering pattern:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

You can use either `h=` or `k=` arguments to `cutree()`

``` r
cutree(hc, k=4)
```

     [1] 1 2 1 2 2 2 2 1 2 2 2 1 1 1 2 1 2 1 1 1 2 2 1 1 2 2 1 1 1 1 3 3 3 3 4 4 3 3
    [39] 4 4 3 3 3 4 3 4 3 3 3 4 4 4 3 4 4 4 4 3 4 3

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e. colored by cluster membership from cutting the tree)

``` r
grps<- cutree(hc, h=8)
plot(x, col=grps)
```

![](class07_files/figure-commonmark/unnamed-chunk-16-1.png)

## Principal Component Analysis (PCA)

PCA is a dimensionality reduction method that is popular for revealing
patterns in complex datasets.

### Analysis of UK food data

Let’s look at some data on eating habits of folks from the UK to see if
there are patterns and trends that have some regions being distinct from
others.

## Data import

The data is made avilable in CSV format so we can use `read.csv()`:

``` r
x<- read.csv("https://tinyurl.com/UK-foods", row.names=1)
x
```

                        England Wales Scotland N.Ireland
    Cheese                  105   103      103        66
    Carcass_meat            245   227      242       267
    Other_meat              685   803      750       586
    Fish                    147   160      122        93
    Fats_and_oils           193   235      184       209
    Sugars                  156   175      147       139
    Fresh_potatoes          720   874      566      1033
    Fresh_Veg               253   265      171       143
    Other_Veg               488   570      418       355
    Processed_potatoes      198   203      220       187
    Processed_Veg           360   365      337       334
    Fresh_fruit            1102  1137      957       674
    Cereals                1472  1582     1462      1494
    Beverages                57    73       53        47
    Soft_drinks            1374  1256     1572      1506
    Alcoholic_drinks        375   475      458       135
    Confectionery            54    64       62        41

> Q1. How many rows and columns are in your new data from named x?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

Some plots:

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](class07_files/figure-commonmark/unnamed-chunk-19-1.png)

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](class07_files/figure-commonmark/unnamed-chunk-20-1.png)

### Pairs plots and heatmaps

One plot that can be useful for relatively small datasets is a `pairs()`
plot:

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](class07_files/figure-commonmark/unnamed-chunk-21-1.png)

> **Key-point**: Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

## PCA to the rescue!

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca<-prcomp(t(x))
```

We can see how well our PCA results are doing in terms of the *variance
captured* from the original data in each PC.

``` r
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make a results
figure often called a PCA plot (or score-plot).

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

``` r
library(ggplot2)

ggplot(pca$x)+
  aes(PC1, PC2)+
  geom_point(col=c("orange", "red", "blue", "green"))
```

![](class07_files/figure-commonmark/unnamed-chunk-26-1.png)

A “loadings” plot can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of oure result object:

``` r
pca$rotation
```

                                 PC1          PC2         PC3          PC4
    Cheese              -0.056955380  0.016012850  0.02394295 -0.409382587
    Carcass_meat         0.047927628  0.013915823  0.06367111  0.729481922
    Other_meat          -0.258916658 -0.015331138 -0.55384854  0.331001134
    Fish                -0.084414983 -0.050754947  0.03906481  0.022375878
    Fats_and_oils       -0.005193623 -0.095388656 -0.12522257  0.034512161
    Sugars              -0.037620983 -0.043021699 -0.03605745  0.024943337
    Fresh_potatoes       0.401402060 -0.715017078 -0.20668248  0.021396007
    Fresh_Veg           -0.151849942 -0.144900268  0.21382237  0.001606882
    Other_Veg           -0.243593729 -0.225450923 -0.05332841  0.031153231
    Processed_potatoes  -0.026886233  0.042850761 -0.07364902 -0.017379680
    Processed_Veg       -0.036488269 -0.045451802  0.05289191  0.021250980
    Fresh_fruit         -0.632640898 -0.177740743  0.40012865  0.227657348
    Cereals             -0.047702858 -0.212599678 -0.35884921  0.100043319
    Beverages           -0.026187756 -0.030560542 -0.04135860 -0.018382072
    Soft_drinks          0.232244140  0.555124311 -0.16942648  0.222319484
    Alcoholic_drinks    -0.463968168  0.113536523 -0.49858320 -0.273126013
    Confectionery       -0.029650201  0.005949921 -0.05232164  0.001890737

``` r
ggplot(pca$rotation)+
  aes(PC1, row.names(pca$rotation))+
  geom_col()
```

![](class07_files/figure-commonmark/unnamed-chunk-28-1.png)

> Q2. Which approach to solving the ‘row-names problem’ mentioned above
> do you prefer and why? Is one approach more robust than another under
> certain circumstances?

I prefer the `read.csv` because it imports the row names directly on top
without deleting anything, unlike the first approach.

> Q3. Changing what optional argument in the above barplot() function
> results in the following plot?

Changing the `beside` argument from `TRUE` to `FALSE`.

> Q4. Changing what optional argument in the above ggplot() code results
> in a stacked barplot figure?

Changing the `dodge` to `stack` in `geom_col()`.

> Q5. We can use the `pairs()` function to generate all pairwise plots
> for our countries. Can you make sense of the following code and
> resulting figure? What does it mean if a given point lies on the
> diagonal for a given plot?

A point on the intersection means that the two countries consume the
same amount of that particular food. Points farther from the diagonal
means greater differences between the two countries.

> Q6. Based on the pairs and heatmap figures, which countries cluster
> together and what does this suggest about their food consumption
> patterns? Can you easily tell what the main differences between N.
> Ireland and the other countries of the UK in terms of this data-set?

England, Wales, Scotland are clustered together, so they are more
similar. Northern Ireland is farther apart, showing more distinct
differences in dietary habits.

Q7 and Q8 are graphed above.

> Q9. Generate a similar ‘loadings plot’ for PC2. What two food groups
> feature prominantely and what does PC2 maninly tell us about?

Soft drinks and fresh potatoes. PC2 mainly tell us about the
similarities and differences in food consumption of these countries.
