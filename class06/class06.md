# Class 6: R functions
Xinxin Zhang (A18121432)

## Background

All functions in R have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more comma seperated inputs that go inside
  the brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

## A first function

Here we will create a function `add()` to add numbers together.

> **Q1a.** Your first version of the function should add two input
> numbers together. For example, add(4, 7) should return 11.

``` r
add <- function(x, y=0) {
  x + y
}
```

Let’s test our new function:

``` r
add(1,100)
```

    [1] 101

How about:

``` r
add(10)
```

    [1] 10

``` r
add <- function(x, y=0, z=0) {
  x + y + z
}
```

``` r
add(10,10,100)
```

    [1] 120

So answering Q1a:

``` r
add(4,7)
```

    [1] 11

> **Q1b.** For you second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ).

``` r
add <- function(x, y=0) {
  sum(x, y)
}
```

``` r
add( c(4,7,10) )
```

    [1] 21

``` r
add (4,7)
```

    [1] 11

> **Q1c.** Finally, on your own (outside of class) create a third
> version of your function that can add any number of inputs that the
> user provides. For example, add(1, 2, 3, -4) should return 2. Hint:
> explore the … (dots) argument or the base R function sum().

``` r
add <- function(...) {
  sum(1,2,3,-4)
}
```

``` r
add (1,2,3,-4)
```

    [1] 2

## A generate DNA function

Write a function generate_dna() that returns a random DNA sequence of a
length specified by the user.

> **Q2a.** Your first version should return a multi-element vector of
> single character nucleotides. For example generate_dna(6) might return
> “A”, “T”, “T”, “G”, “A”, “C”.

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, `for()`,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. There are two **required
arguments** (i.e. inputs I must give that dont have a default value)

``` r
sample(x=1:10, size=4)
```

    [1]  9  7  5 10

We can use this with “A” “C” “G” and “T” as input x to make randon
nucleotide sequences:

``` r
sample(x=c("A", "C", "G", "T"), size=5, replace=TRUE)
```

    [1] "G" "A" "A" "G" "T"

Cool! We have a working snipet of code that does something useful! This
can serve as the “body” of our first `generate_dna()` function.

``` r
generate_dna <- function(len){
  sample(x=c("A", "C", "G", "T"), size=len, replace=TRUE)
}
```

``` r
generate_dna(6)
```

    [1] "G" "G" "C" "T" "T" "G"

> **Q2b.** Your second version should optionally be able to return
> either a multi-element vector of single character nucleotides (as
> before) or a single character string (not a vector of single letters
> but a singe vector of multiple letters). For example “AAGGCTG”.

The functions `paste()`, `paste0()`, and `if()` might be useful here…

``` r
paste(c("A", "C", "A"), collapse="")
```

    [1] "ACA"

``` r
flag <- FALSE
if(flag){
  cat("Look at me! We are in here")
} else{
  cat("Nooooo!")
}
```

    Nooooo!

Let’s combine these two things into our new improved function:

``` r
generate_dna <- function(len, collapse=FALSE){
  
  # Multi-element nucleotide vector 
  s <- sample(x=c("A", "C", "G", "T"), size=len, replace=TRUE)
  
  if(collapse){
    ## Make a single element vector 
    s<-paste(s, collapse="")
    #cat("You picked true!!")
  }
  return(s)
}
```

``` r
generate_dna(6, collapse=T)
```

    [1] "TCGCTG"

``` r
generate_dna(6, collapse=F)
```

    [1] "A" "G" "G" "G" "G" "A"

``` r
generate_dna(6, collapse=T)
```

    [1] "GCGGCA"

``` r
generate_dna(6)
```

    [1] "C" "G" "A" "A" "A" "A"

> **Q2c.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length.

``` r
len <- 90
paste(">len", len, sep="")
```

    [1] ">len90"

``` r
generate_dna <- function(len, fasta=FALSE){
  
  # Multi-element nucleotide vector 
  s <- sample(x=c("A", "C", "G", "T"), size=len, replace=TRUE)
  
  if(fasta){
    # Make a single element vector 
    s<-paste(s, collapse="")
    
    #FASTA <id line
    id <- paste(">length", len, sep="")
    s <- paste(id, s, sep="\n")
    cat(s)
  }
  return(s)
}
```

``` r
x<-generate_dna(10, fasta=T)
```

    >length10
    ACTGTGCGTT

## A new generate protein function

> **Q3.** Write a function generate_protein() that returns a random
> peptide/protein sequence of a length specified by the user. For
> example generate_protein(6) might return “WQRTAG”.

``` r
## from page 1 of lab-sheet
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
```

``` r
generate_protein <- function(len, fasta=FALSE){
  aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
  
  # Multi-element amino acid vector
  s <- sample(x=aa, size=len, replace=TRUE)
  
  if(fasta){
    # Make a single element vector 
    s<-paste(s, collapse="")
    
    #FASTA <id line
    id <- paste(">length", len, sep="")
    s <- paste(id, s,"\n", sep="\n")
    cat(s)
  }
  return(s)
}
```

``` r
x<- generate_protein(20, fasta=T)
```

    >length20
    DIKPFRCLEPSPHFLTTWKY

> **Q4.** Adapt and use your generate_protein() function to generate a
> series of random protein sequences ranging from 6 to 13 amino acids in
> length (one sequence per length).

``` r
x<- generate_protein(6, fasta=T)
```

    >length6
    YMLNAG

``` r
x<- generate_protein(7, fasta=T)
```

    >length7
    GVVYCRH

``` r
x<- generate_protein(8, fasta=T)
```

    >length8
    TWHDPTYV

``` r
x<- generate_protein(9, fasta=T)
```

    >length9
    YKNWLRFNS

``` r
x<- generate_protein(10, fasta=T)
```

    >length10
    YKQVVYKAAR

``` r
x<- generate_protein(11, fasta=T)
```

    >length11
    YVPHRYCDIYE

``` r
x<- generate_protein(12, fasta=T)
```

    >length12
    QKAEKWSLYCDW

``` r
x<- generate_protein(13, fasta=T)
```

    >length13
    EWMPDWCVCKGFQ

We can do this with a `for()` loop:

``` r
for(len in 6:13){
  x<-generate_protein(len, fasta=T)
}
```

    >length6
    ITNMTD

    >length7
    PAGMLVW

    >length8
    VWQNQRNH

    >length9
    VVAECQTKS

    >length10
    IATKFWNECS

    >length11
    QYPSDEDMFSC

    >length12
    MLEHFIGIMLCQ

    >length13
    STRMCDVLIKFPK

``` r
sapply(3:13, generate_protein, fasta=T)
```

    >length3
    NTC

    >length4
    TQQT

    >length5
    AQAYL

    >length6
    ERTHVD

    >length7
    TCAIIHM

    >length8
    EWYVFSQF

    >length9
    RYDCFLSSM

    >length10
    HHGYWPRGYA

    >length11
    MGHDSCQTAWT

    >length12
    CTFCCMAMDQPS

    >length13
    RPGAGNSPAPFWS

     [1] ">length3\nNTC\n\n"            ">length4\nTQQT\n\n"          
     [3] ">length5\nAQAYL\n\n"          ">length6\nERTHVD\n\n"        
     [5] ">length7\nTCAIIHM\n\n"        ">length8\nEWYVFSQF\n\n"      
     [7] ">length9\nRYDCFLSSM\n\n"      ">length10\nHHGYWPRGYA\n\n"   
     [9] ">length11\nMGHDSCQTAWT\n\n"   ">length12\nCTFCCMAMDQPS\n\n" 
    [11] ">length13\nRPGAGNSPAPFWS\n\n"

## BLASTp search against nr - are our peptides “unique in nature”?

> **Q5.** Take your FASTA-formatted peptides from Q4 and run them as a
> single BLASTp search against the Non-redundant protein sequences (nr)
> database at https://blast.ncbi.nlm.nih.gov/. For this question do not
> restrict the organism (leave the Organism field blank so that the full
> nr database is searched).

| Length | %coverage | %ide  | Unique (Y/N) |
|--------|-----------|-------|--------------|
| 6      | 100       | 100   | N            |
| 7      | 100       | 100   | N            |
| 8      | 100       | 87.50 | Y            |
| 9      | 100       | 88.89 | Y            |
| 10     | 100       | 90.91 | Y            |
| 11     | 82        | 88.89 | Y            |
| 12     | 92        | 81.82 | Y            |
| 13     | 77        | 99    | Y            |

> **Q5a.** At which sequence length do your randomly generated peptides
> start to look “unique in nature” (i.e. no 100% coverage + 100%
> identity hit)?

Lengths 8 to 13.

> **Q5b.** Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20^𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe.

Very short peptides are almost always found in nr because if a peptide
is only of length 3, that’s only 20^3, which is 8000 possible sequences.
But if the length is 20, then there will be 1.048 x 10^26 possibilities,
which is more than the known sequences in proteins.

## Connecting your findings to immunology (MHC class II and T-cell activation)

> **Q6.** In 3–6 sentences total and using your Q5 data and the
> reasoning from Q5b, what do you think this minimum length is and why
> might it be a bad design choice for the immune system to present very
> short peptides?

I would predict it to be about 8 amino acids from previous. If the
minimum length is too short, then the immune system might have
difficulties identifying and differing self and foreign. So longer amino
acids will help it to be more specialized and accurate.
