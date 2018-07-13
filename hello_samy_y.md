---
title: "Use of  mixed model for longitudinal data in homogenous population"
author: "Cécile Proust-Lima"
date: "`r Sys.Date()`"
output: 
  rmarkdown::html_vignette:
    toc: true # table of content true
    toc_depth : 4  
vignette: >
  %\VignetteIndexEntry{Vignette Title}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---




```{r setup, include = FALSE}
library(stringr)
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
  
)
```
&nbsp;

If you have longitudinal data you can use Mixed Models especially the LCMM package in R to analyse and interprete them. We will explain the Gaussian case and the non-Gaussian case.
Let's introduce some definitions on the models prior to explain how can we use the LCMM package. 

&nbsp;

# Background and some definitions on the models 

## Distinctions between latent variables, latent classes and latent processes

There exists a large number of models with latent variables and there exists many types of latent variables. A latent variable is a standard (random) variable except that it is not observed. For instance, a random-effect is a continuous latent variable. 

A latent class structure is a categorical latent variable. It corresponds to unknown groups of subjects. Each subject belongs to one and only one latent class/group. 

Models with latent classes are used to: 
 
- describe profiles of trajectory
- identify groups of subjects with distinct mean trajectories
- classify subjects
- ...
- link a type of trajectory with a type of risk of event (in joint models)


A latent process $(\Lambda(t))$ is a dynamic concept, it involves time $t$. It corresponds to a set of latent variables defined over time (usually continuous time): at each time $t$, $\Lambda(t)$ is a latent variable.

Latent processes are the underlying quantities of interest when focusing on longitudinal data. 

## The latent process mixed model

As defined in Proust-Lima et al. (2006, 2013), the *latent process mixed model* defines a linear mixed model at a latent process level:
$$\Lambda(t) = X(t) \beta + Z(t)u_i +w_i(t)$$

where:

- $X(t)$ and $Z(t)$ are vectors of covariates ($Z(t)$ included in $X(t)$);
- $\beta$ are the fixed effects (i.e., population mean effects);
- $u_i$ are the random effects (i.e., individual effects) that are distributed according to a zero-mean multivariate normal distribution with $B$ covariance matrix;
- $(w_i(t))$ is a Gaussian process that might be added in the model to relax the intra-subject correlation structure. 

The relationship between the linear predictor ($X(t) \beta + Z(t)u_i +w_i(t)$) and the observations $Y_{ij}$ (for subject $i$ and occasion $j$) is defined simultaneously as: 

$$H(Y_{ij} ; \eta) =  \Lambda(t_{ij})+\epsilon_{ij}$$



where: 

- $t_{ij}$ is the time of measurement for subject $i$ and occasion $j$;
- $\epsilon_{ij}$ is an independent Gaussian error with mean zero and variance $1$;
- $H$ is the link function (parameterized by $\eta$) that transforms the observations to make them "normal": the link functions *normalizes* the observations. 

For the transformation, different parametric families are used with observations considered as continuous: 

- the linear family : it gives the linear mixed model
- the  Beta cumulative distribution family
- the family of (quadratic I-) splines 

For discrete observations considered as ordinal, another very close model used thresholds to link $Y_{ij}$ to $\Lambda(t_{ij})+\epsilon_{ij}$. 


# LCMM function for estimating a latent process mixed model


The package LCMM includes 4 different main function(`lcmm`, `hlme`, `multlcmm`, `Jointlcmm`). For the current objective we will focus on lcmm function.
This function is useful each time a psychometric test or any other scale with limited metrological properties is analyzed. This can be in a longitudinal context (context in which major biases are expected) but also in cross-sectional context. 

## Package installation

If the package lcmm is not installed, install it:

```{r,eval=FALSE}
install.packages("lcmm")
```

Each time you will open a R session, you will first have to load the lcmm library:

```{r,results='hide',message=FALSE,warning=FALSE}
library(lcmm)
```

## Data example: paquid

In the remainder, we will work on the paquid subsample available in the package. This is a sample of 500 subjects from Gironde with more subjects with dementia than expected. The data are in the longitudinal format. 
&nbsp;

For loading the data:

&nbsp;

```{r}
data(paquid)
```

&nbsp;

For visualizing the data (head of the table only):

&nbsp;

```{r,comment=''}
head(paquid)
```
&nbsp;

For obtaining a quick summary of the data:

&nbsp;

```{r,comment=''}
summary(paquid)
```
&nbsp;

Here is the example given in the companion paper of the package (see references at the end):

&nbsp;

```{r,message=FALSE,echo=FALSE}
#first we recenter and scale age to avoid numerical problems

paquid$age65 <- (paquid$age - 65)/10
```

```{r,eval=FALSE,message=FALSE}
#reminder : 

lcmm(fixed, mixture, random, subject, classmb, ng = 1, idiag = FALSE,nwg = FALSE, link = "linear", intnodes = NULL, epsY = 0.5,cor = NULL, data, B, convB = 1e-04, convL = 1e-04, convG = 1e-04,maxiter = 100, nsim = 100, prior, range = NULL, subset = NULL,na.action = 1, posfix = NULL, partialH = FALSE, verbose = TRUE,
  returndata = FALSE)

``` 

## Model considered : 

$$CESD_{ij} = \beta_{0} + \beta_{1}age65_{ij}+\beta_{2}age65Â²_{ij}+\beta_{3}male_{i}+\beta_{4}age65_{ij}male_{i}+\beta_{5}age65_{ij}Â²male_{i} +u_{0i}+u_{1i}age65_{ij}+u_{2i}age65_{ij}Â²+\epsilon_{ij}$$


### Gaussian data case 

#### Linear family

```{r mlintest,message=FALSE}

mlin <- lcmm(CESD ~ age65*male, random=~ age65 ,subject='ID',data=paquid) #link= linear 
```

### Non-gaussian data : Curvilear mixed models 


However, sometimes the linear model is not the best model to fit our data. So, we can change the link function as we said previously. Consequently we have :

#### Beta cumulative distribution family 


```{r test2,message=FALSE, results='hide'}

mbeta <- lcmm(CESD ~ age65*male, random=~ age65 ,subject='ID',data=paquid,link='beta')
```

#### Family of  splines 
```{r test7,message=FALSE}
mspl <- lcmm(CESD ~ age65*male, random=~ age65 ,subject='ID',data=paquid,link='splines')
```

#### Family of (quadradic I-) splines 

```{r test8,message=FALSE}
mspl5q <- lcmm(CESD ~ age65*male, random=~ age65 ,subject='ID',data=paquid,
               link='5-quant-splines')
```

&nbsp;

Objects mlin, mbeta, mspl and mspl5q are latent process mixed models that assume the exact same trajectory for the underlying latent process but different link functions: linear,BetaCDF, I-splines with 5 equidistant knots (default with link='splines') and I-splines with 5 knots at percentiles, respectively. Note that mlin reduces to a standard linear mixed model (link='linear' by default). The only difference with a hlme object is the parameterization for the intercept and the residual standard error that are considered as rescaling parameters. Now, the aim is to compare these different models and choose the best. The best model can be selected in terms of goodness-of-fit using measure such as $AIC$ or $UACV$.  
&nbsp;

The `summarytable` give us these informations.  

&nbsp;

```{r test3,message=FALSE, comment=''}
summarytable(mlin,mbeta,mspl,mspl5q)
```

```{r test5,message=FALSE,comment=''}
#create a data frame 

summary <- data.frame(summarytable(mlin,mbeta,mspl,mspl5q))[,-c(1,5)]
```

```{r test4,message=FALSE, comment=''}
#join AIC AND UACV criteria 

summary$AIC <- c(mlin$AIC,mbeta$AIC,mspl$AIC,mspl5q$AIC)
summary$UACV <- c(mlin$UACV,mbeta$UACV,mspl$UACV,mspl5q$UACV)
summary 
```
&nbsp;

In this specific case, the Beta link and the Splines (with 5 knots at quantiles) link are selected depending on the chosen criterion (quite rare case).   

The fixed effect estimates are given in the summary of the model:

&nbsp;

```{r,message=FALSE,comment=''}
summary(mbeta) 
```
&nbsp;

The estimated transformations are: 

&nbsp;
          
```{r testprint,message=FALSE, fig.height=5, fig.width=7}
col <- rainbow(5)
plot(mlin,which="linkfunction",bty='l',ylab="CES-D",col=col[1],lwd=2,
xlab="underlying latent process")
plot(mbeta,which="linkfunction",add=TRUE,col=col[2],lwd=2)
plot(mspl,which="linkfunction",add=TRUE,col=col[3],lwd=2)
plot(mspl5q,which="linkfunction",add=TRUE,col=col[4],lwd=2)
legend(x="topleft",legend=c("linear", "beta","splines (5equidistant)",
"splines (5 at quantiles)"),lty=1,col=col,bty="n",lwd=2)
```

&nbsp;

Confidence bands of the transformations can be obtained by the Monte Carlo method:

&nbsp;                         
     
```{r,message=FALSE,echo=FALSE,  fig.height=5, fig.width=7}
col <- rainbow(5)
plot(mlin,which="linkfunction",bty='l',ylab="CES-D",col=col[1],lwd=2,
     xlab="underlying latent process")
plot(mbeta,which="linkfunction",add=TRUE,col=col[2],lwd=2)
plot(mspl,which="linkfunction",add=TRUE,col=col[3],lwd=2)
plot(mspl5q,which="linkfunction",add=TRUE,col=col[4],lwd=2)
legend(x="topleft",legend=c("linear", "beta","splines (5equidistant)",
              "splines (5 at quantiles)"),lty=1,col=col,bty="n",lwd=2)
linkspl5q <- predictlink(mspl5q,ndraws=2000)
plot(linkspl5q,add=TRUE,col=col[4],lty=2, shades = TRUE)
legend(x="left",legend=c("95% confidence bands","for splines at quantiles"),lty=c(2,NA),
       col=c(col[4],NA),bty="n",lwd=1)
```                    

&nbsp;

The fit of the model can be assessed with plots for residuals and for the comparison between predictions and observations: 

&nbsp;

```{r,message=FALSE,eval=TRUE,  fig.height=5, fig.width=7}
plot(mspl5q)
```


```{r,message=FALSE,eval=TRUE,  fig.height=5, fig.width=7}

plot(mspl5q,which="fit",var.time="age65",bty="l",xlab="(age-65)/10",break.times=8,
ylab="latent process",lwd=2,marg=F,ylim=c(-1,2), shades = TRUE)
```

&nbsp;

The predicted trajectories can be computed in the natural scale of the dependent variable:

&nbsp;

```{r,message=FALSE,eval=TRUE}
datnew <- data.frame(age=seq(65,95,length=100))
datnew$age65 <- (datnew$age - 65)/10
datnew$male <- 0
women <- predictY(mspl5q,newdata=datnew,var.time="age",draws=TRUE)
datnew$male <- 1
men <- predictY(mspl5q,newdata=datnew,var.time="age",draws=TRUE)
```
&nbsp;

And then plotted:

&nbsp;
```{r,message=FALSE,  fig.height=5, fig.width=7}
plot(women,lwd=c(2,1),type="l",col=6,ylim=c(0,20),xlab="age in year",ylab="CES-D",bty="l"
,legend=NULL, shades = TRUE)
plot(men,add=TRUE,col=4,lwd=c(2,1), shades = TRUE)
legend(x="topleft",bty="n",ncol=2,lty=c(1,1,2,2),col=c(6,4,6,4),
legend=c("women","men", "   95% CI", "   95% CI"),lwd=c(2,2,1,1))
```

