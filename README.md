
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mgeenpe

The goal of mgeenpe is to fit marginal proportional hazard model for
balance and imbalance clustered survival data under the right censoring
mechanism.

## Installation

You can install the development version of mgeenpe like so:

``` r
install.packages("devtools")
devtools::devtools("Yangcc123/mgeenpe")
```

## Example

This is a basic example which shows you how to solve a common problem:

## 1.QIF method for balance clustered survival data

``` r
library(mgeenpe)
#> 载入需要的程辑包：Matrix
#> 载入需要的程辑包：ncvreg
#> 载入需要的程辑包：survival
data("balteeth")
formula1 = Surv(balteeth$time, balteeth$cens)~Decayed + sAge +Smoking+filled_tooth_sum 


# balance qif method using AR1 correlation structure
qifph_AR1 = qifph(formula1,balteeth,"AR1")
# balance qif method using EXC correlation structure
qifph_EXC = qifph(formula1,balteeth,"EXC")
```

## 2.NPE method for balance clustered survival data

``` r
options(warn = -1)
# balance GEE method using estimated correlation structure
beta_Lambda = geeph(formula1,data = balteeth,corstr = "IND")
gee_mat= geemat(formula1,data = balteeth,beta_Lambda)
R_est = ginv(gee_mat$corr_matrix_estimated)
NPE = geeph(formula1,data = balteeth,corstr = "def",R_def = R_est)
```

## 3.GEE method for balance clustered survival data

``` r
# balance GEE method using EXC correlation structure
geeph_EXC = geeph(formula1,data = balteeth,corstr = "EXC")
# balance GEE method using AR1 correlation structure
geeph_AR1 = geeph(formula1,data = balteeth,corstr = "AR1")
```

## 4.QIF method for imbalance clustered survival data

``` r

data("imbteeth")
formula2 = Surv(imbteeth$time, imbteeth$cens)~Plaque + Decayed +decay_recur+DF+ Gender+Diabetes

# imbalance qif method using AR1 correlation structure
imbqifph_AR1 = imbqifph(formula2,imbteeth,"AR1")
# imbalance qif method using EXC correlation structure
imbqifph_EXC = imbqifph(formula2,imbteeth,"EXC")
```

## 5.NPE method for imbalance clustered survival data

``` r
# imbalance GEE method using estimated correlation structure
options(warn = -1)
beta_Lambda_imb = imbgeeph(formula2,data = imbteeth,corstr = "IND")
gee_mat_imb = imbgeemat(formula2,data = imbteeth,beta_Lambda_imb)
#> 
#> 载入程辑包：'dplyr'
#> The following object is masked from 'package:MASS':
#> 
#>     select
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
R_est_imb = ginv(gee_mat_imb$corr_matrix_estimated)
imbNPE = imbgeeph(formula2,data = imbteeth,corstr = "def",custom_mat = R_est_imb)
```

## 6.GEE method for imbalance clustered survival data

``` r
# imbalance GEE method using EXC correlation structure
imbgeeph_EXC = imbgeeph(formula2,data = imbteeth,corstr = "EXC")
# imbalance GEE method using AR1 correlation structure
imbgeeph_AR1 = imbgeeph(formula2,data = imbteeth,corstr = "AR1")
```
