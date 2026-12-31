data follicular_in;
	infile datalines dsd truncover;
	length path1 $4 relsite $1 ch $1 rt $1 resp $2;
	input age path1 $ hgb ldh clinstg blktxcat relsite $ ch $ rt $ survtime stat dftime dfcens resp $ stnum;
datalines;
56,NH04,140,,2,1,B,,Y,0.6981519507,1,0.2381930185,1,CR,1
36,NH02,130,,2,1,D,,Y,14.502395619,1,12.41889117,1,CR,2
39,NH02,140,,2,3,,Y,Y,4.9144421629,1,0.0027378508,1,NR,3
37,NH03,140,,1,1,,,Y,15.685147159,1,15.685147159,1,CR,4
61,NH04,110,,2,2,,,Y,0.2354551677,1,0.0027378508,1,NR,5
69,NH02,120,,1,1,,,Y,8.4188911704,1,8.4188911704,1,CR,6
57,NH04,110,,2,0,,,Y,25.149897331,1,25.149897331,1,CR,7
32,NH04,120,,2,0,,,Y,31.101984942,0,31.101984942,0,CR,8
24,NH03,110,,2,2,,,Y,14.57357974,0,14.57357974,0,CR,9
49,NH04,110,,2,3,B,,Y,22.663928816,1,0.8076659822,1,CR,10
44,NH04,130,,2,3,D,,Y,15.260780287,1,5.6153319644,1,CR,11
82,NH03,120,,1,3,,,Y,1.7248459959,1,0.0027378508,1,NR,12
58,NH04,130,,1,2,D,,Y,15.559206023,1,13.048596851,1,CR,13
32,NH04,140,,2,2,D,,Y,2.5626283368,1,0.1505817933,1,CR,14
51,NH04,140,,2,2,,,Y,29.667351129,1,29.667351129,1,CR,15
73,NH03,130,,2,2,D,,Y,3.3045859001,1,2.1930184805,1,CR,16
64,NH02,130,,1,1,D,,Y,1.9986310746,1,0.4052019165,1,CR,17
56,NH04,129,,1,2,D,,Y,11.613963039,1,11.184120465,1,CR,18
38,NH03,160,,2,2,,,Y,11.274469541,0,11.274469541,0,CR,19
68,NH02,160,,2,0,D,,Y,4.7364818617,1,4.0054757016,1,CR,20
55,NH04,160,,1,0,,,Y,6.9733059548,1,6.9733059548,1,CR,21
58.1,NH02,116,,2,3,D,,Y,2.4832306639,1,1.4373716632,1,CR,22
77,NH03,130,,2,2,D,,Y,3.7371663244,1,0.3312799452,1,CR,23
54,NH02,140,,2,0,,,Y,29.256673511,0,29.256673511,0,CR,24
75,NH04,140,,2,2,,,Y,8.3613963039,1,0.0027378508,1,NR,25
54,NH03,160,,1,2,D,,Y,6.4257357974,1,4.1478439425,1,CR,26
71,NH04,130,,1,2,,,Y,1.0075290897,1,0.0027378508,1,NR,27
77,NH04,130,,1,0,,,Y,5.6290212183,1,5.6290212183,1,CR,28
70,NH04,140,,1,1,D,,Y,5.2648870637,1,0.7118412047,1,CR,29
49,NH04,140,,2,2,D,,Y,13.629021218,1,13.333333333,1,CR,30
48,NH02,130,,1,0,,,Y,28.750171116,0,28.750171116,0,CR,31
31,NH04,110,,2,2,,,Y,28.610540726,0,28.610540726,0,CR,32
56,NH04,130,,1,0,,,Y,16.076659822,0,16.076659822,0,CR,33
49,NH04,130,,2,0,,,Y,11.731690623,1,11.731690623,1,CR,34
70,NH02,130,,2,2,,Y,Y,0.5557837098,1,0.0027378508,1,NR,35
42,NH04,140,,1,2,,,Y,28.331279945,0,28.331279945,0,CR,36
36,NH03,160,,1,2,,,Y,18.406570842,1,18.406570842,1,CR,37
58,NH04,150,,1,0,D,,Y,1.3360711841,1,1.1553730322,1,CR,38
59,NH04,120,,1,2,D,,Y,2.0506502396,1,1.6728268309,1,CR,39
66,NH04,130,,1,2,D,,Y,5.5523613963,1,1.5085557837,1,CR,40
44,NH04,130,,2,0,,Y,Y,0.4599589322,1,0.0027378508,1,NR,41
76,NH02,140,,2,2,,,Y,9.8042436687,1,0.0027378508,1,NR,42
69,NH03,140,,1,2,,,Y,6.5160848734,1,6.5160848734,1,CR,43
64,NH04,150,,2,3,D,,Y,1.2320328542,1,0.4052019165,1,CR,44
56,NH04,150,,1,2,D,,Y,20.917180014,1,0.4161533196,1,CR,45
64,NH04,140,,1,2,B,,Y,2.1875427789,1,1.2840520192,1,CR,46
32,NH04,150,,1,3,,,Y,16.479123888,0,16.479123888,0,CR,47
60,NH04,130,,1,3,D,,Y,4.7802874743,1,2.2861054073,1,CR,48
53,NH04,140,,1,0,,,Y,25.53045859,0,25.53045859,0,CR,49
22,NH02,140,,2,1,,,Y,27.34017796,0,27.34017796,0,CR,50
66,NH02,140,,2,2,D,,Y,4.4052019165,1,2.1273100616,1,CR,51
48,NH04,130,,1,3,D,,Y,1.2375085558,1,0.1998631075,1,CR,52
29,NH02,130,,2,1,,,Y,29.333333333,0,29.333333333,0,CR,53
49,NH02,150,,2,2,D,,Y,17.481177276,1,1.2977412731,1,CR,54
44,NH04,150,,2,3,B,,Y,0.6598220397,1,0.3668720055,1,CR,55
65,NH02,100,,2,3,,,Y,12.410677618,1,12.410677618,1,CR,56
59,NH04,145,,2,3,D,,Y,8.8843258042,1,1.5195071869,1,CR,57
46,NH03,160,,1,1,D,,Y,11.72347707,1,1.4811772758,1,CR,58
34,NH03,130,,2,2,D,,Y,22.346338125,0,3.1540041068,1,CR,59
55,NH04,140,,2,2,B,,Y,13.267624914,1,1.0704996578,1,CR,60
73,NH04,110,,1,3,,Y,Y,0.5941136208,1,0.0027378508,1,NR,61
56,NH04,120,,2,2,,,Y,14.458590007,0,14.458590007,0,CR,62
78,NH02,140,,2,2,D,,Y,0.5776865161,1,0.3915126626,1,CR,63
48,NH04,140,,2,2,,,Y,24.621492129,1,24.621492129,1,CR,64
63,NH04,150,,2,3,D,,Y,8.1232032854,1,0.2409308693,1,CR,65
57,NH02,150,,1,1,,,Y,10.064339493,1,10.064339493,1,CR,66
56,NH04,150,,2,2,,,Y,16.83504449,1,16.83504449,1,CR,67
38,NH04,130,,1,1,D,,Y,20.134154689,1,0.7091033539,1,CR,68
35.8,NH04,128,,2,0,B,,Y,23.764544832,1,0.4161533196,1,CR,69
72,NH04,130,,1,0,D,,Y,3.7645448323,1,1.4182067077,1,CR,70
62,NH04,130,,2,2,,,Y,14.926762491,1,14.926762491,1,CR,71
66,NH02,130,,1,1,,,Y,24.13963039,1,21.264887064,1,CR,72
52,NH04,130,,1,3,,,Y,26.64202601,0,26.64202601,0,CR,73
29,NH04,130,,1,3,D,,Y,2.4503764545,1,0.5694729637,1,CR,74
71,NH04,110,,2,2,,,Y,0.4325804244,1,0.0027378508,1,NR,75
62,NH04,120,,1,3,D,,Y,2.0479123888,1,0.1861738535,1,CR,76
56,NH02,140,,1,1,D,,Y,12.706365503,1,1.4483230664,1,CR,77
50,NH03,120,,1,1,D,,Y,26.453114305,0,1.3305954825,1,CR,78
35,NH03,140,,2,3,,Y,Y,24.629705681,0,24.629705681,0,CR,79
46,NH03,150,,2,2,D,,Y,18.354551677,1,9.2511978097,1,CR,80
62,NH04,150,,2,0,D,,Y,14.978781656,1,10.945927447,1,CR,81
63,NH04,130,,1,2,,,Y,25.01026694,1,25.01026694,1,CR,82
59,NH02,160,,2,2,D,Y,Y,7.6577686516,1,5.6235455168,1,CR,83
34,NH04,130,,1,0,,,Y,26.028747433,0,26.028747433,0,CR,84
53,NH04,150,,1,2,,,Y,6.045174538,1,6.045174538,1,CR,85
62,NH02,130,,1,0,,,Y,25.927446954,0,25.927446954,0,CR,86
60,NH03,150,,1,1,,,Y,11.663244353,1,11.663244353,1,CR,87
42,NH04,140,,2,0,,,Y,25.67008898,0,25.67008898,0,CR,88
27,NH02,140,,2,3,,,Y,17.84257358,1,17.84257358,1,CR,89
63,NH03,120,,2,2,D,,Y,6.9075975359,1,0.9199178645,1,CR,90
33,NH04,130,,2,0,,,Y,27.676933607,1,27.676933607,1,CR,91
56,NH02,130,,2,3,,Y,Y,24.739219713,1,24.739219713,1,CR,92
60,NH03,120,,2,0,D,,Y,21.837097878,1,6.1848049281,1,CR,93
33.9,NH03,124,10,1,2,D,,Y,23.586584531,1,2.6091718001,1,CR,94
78,NH02,150,,1,2,D,,Y,0.8678986995,1,0.4572210815,1,CR,95
65,NH02,140,,1,1,B,,Y,6.8227241615,1,0.733744011,1,CR,96
40,NH02,140,,2,2,D,Y,Y,5.3169062286,1,3.0581793292,1,CR,97
74,NH02,150,,1,1,D,,Y,6.4996577687,1,6.2231348392,1,CR,98
62,NH02,140,,1,1,D,,Y,6.8364134155,1,0.501026694,1,CR,99
77,NH03,140,,1,1,,,Y,3.6084873374,1,3.6084873374,1,CR,100
;
run;

/*create necessary indicator variables
for event of interest and competing risk*/
/*create agegroup dichotomized at 65*/
/*event of interest: failure from disease, either no response to
treatment or relapse*/
/*competing risk: death without failure*/
/*time to event: dftime*/

data follicular;
	set follicular_in;
	a = (age > 65)+ 0;
	/*we name evcens as the indicator for event of interest*/
	if resp = 'NR' or relsite ^= ' ' then evcens = 1;
	else evcens = 0;
	/*we name crcens as the indicator for competing risk*/
	if resp = 'CR' and relsite = ' ' and stat = 1 then crcens = 1;
	else crcens = 0;
	/*we also define a general indicator for all types of events*/
	/*cens = 0(cesoring), 1(event of interest), 2(competing risk)*/
	cens = evcens + 2*crcens;
run;

/*estimates and tests without covariates*/

/*we ask whether the type-specific hazard functions are the same for all
event types*/

/*first a quick look at the frequencies*/
title "a quick look at the event freuencies";
proc freq data=follicular;
	table cens;
run;

/*a formal test*/
/*we have 541 - 193 = 348 all types of events*/
/*so the expected value given equal type-specific hazard function is
348/2 = 174*/
/*a Pearson chi square statistic is then (272 - 174)^2/174  with degree of freedom 1*/
/*p value <0.0001 and hence reject the null that type-specific hazard function is the same
for different events*/

/*examine if the type specific hazard functions are proportional*/
data failure;
	set follicular;
	event = (cens = 1);
	type = 1;
run;

data death;
	set follicular;
	event = (cens = 2);
	type = 2;
run;

data combine;
	set failure death;
run;

title "examine if the type specific hazard functions are proportional";
proc lifetest data=combine plots = lls;
	time dftime*event(0);
	strata type;
run;	

/*comments to be deleted*/
/*curve for death is lower than the curve for failure, i.e.
the event time to death is longer than the failure*/


/*Examine the smoothed hazard plots using the kernel smoothing option*/
title "examine the smoothed hazard plots using the kernel smoothing option";
proc lifetest data=combine plots = H(BW = 10);
	time dftime*event(0);
	strata type;
run;

/*comments to be deleted*/
/*the sharp increase in the hazard for death can be disregarded, since standard error becomes large
at larger points in time*/
/*as expected, the hazard for death before relapse is lower than the failure to treatment*/

/*a parametric test proposed by Cox and Oakes(1984) for testing the proportional hazard hypothesis*/
title "a parametric test proposed by Cox and Oakes for testing the proportional hazard hypothesis";
proc logistic data=follicular;
	where cens NE 0;
	/*only two event types, do not really need glogit option here*/
	model cens = dftime / link = glogit;
run;

/*comments to be deleted*/
/*effect of event time is highly significant, indicating a rejection of the proportionality hypothesis*/
/*it tells us that the hazard for treatment failur increases more slowly with time than
the hazard for death before relapse. Specifically the ratio decrease by about 100(1 - exp(-0.1817)) = 16.7%
each year. This matches the plot above*/


/*Covariate effects via cox models*/

/*look at whether the effects of covariates are the same or different across event types by fitting a Cox
model to each type.*/

data follicular2;
	set follicular;
	if ch = 'Y' then chemo = 1;
	else chemo = 0;
/*in fact all rt = 'Y' so we could not test its effect*/
/*	if rt = 'Y' then radio = 1;*/
/*	else radio = 0;*/
run;

/*using age as a continuous covariate*/
/*proc phreg data=follicular2;*/
/*	class clinstg(ref = '1') chemo(ref = '0');*/
/*	model dftime*cens(0) = age hgb clinstg chemo;*/
/*run;*/

/*taking a as an indicator of age > 65*/
/*here we treat all event types the same*/
title "covariates effect via cox model: treating all event types as the same";
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1') chemo(ref = '0');
	model dftime*cens(0) = a hgb clinstg chemo;
run;
/*comments to be deleted:*/
/*age group and clinical stage have  highly significant effect on treatment failure.
chemotherapy is marginally significant. Patients who are older than 65 at entry have about twice the risk
of having a treatment failure. Patients who are at clinical stage 2 at entry have about 50% more risk 
of having a treatment failure(no resopnse, relapse or death before relapse). Patients having chemotherapy 
have about 25% reduced risk of having experiencing a treatment failure. The global test for regression coefficients
suggest that there are defintely some effect from these covariates(p value around 0.001).*/

title "consider only event of interest";
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1') chemo(ref = '0');
	model dftime*cens(0, 2) = a hgb clinstg chemo;
run;
/*or equivalently*/
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1') chemo(ref = '0');
	model dftime*evcens(0) = a hgb clinstg chemo;
run;

/*comments to be deleted:*/
/*age group and clinical stage have highly sigificant effect on event of interest, i.e.
no response or relapse. chemotherapy is marginally significant. Patients who are older than 65 have about
50% more risk of having no response or relapse, patients who are at clinical stage 2 have about 60% more risk of 
having no response or relapse. Patients having chemotherapy have about 30% reduced risk of having no response or 
relapse. The global test for regression coefficients still tell covariates effect are significant (p value <0.001)*/

title "consider the competing risk as event";
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1') chemo(ref = '0');
	model dftime*cens(0, 1) = a hgb clinstg chemo;
run;
/*or equivalently*/
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1') chemo(ref = '0');
	model dftime*crcens(0) = a hgb clinstg chemo;
run;
/*comments to be deleted*/
/*only age group has significant effect on death before relapse. It tells that patients above age of 65
have about 6.5 times the risk of death before relapse than patients who are under 65.*/
/*This is not surprising to see. Since we are looking at death before relapse, covariates reflecting
the condition of  cell-lymphoma should not be directly contributing to the death. Age is a significant here because
older peole in general sustain high risk of death due to other causes.*/

/*comments to be deleted*/
/*coefficients can differ greatly across different event types. But perhaps these differences are merely the result of 
random variation.[cite allison here]. What we need is a test of null hypothesis beta_j = beta for all j, where beta_j
is the vector of coefficients for event type j.A test statistic is readly constructed from output given by proc phreg.
For each model, proc phreg reports -2*log-likelihood(for the model with covariates). For the three models we just estimated
the values are:
All types combined: 3888.993
event of interest(no response or relapse): 3140.689
competing risk(death before relapse): 719.480
The sume of event types is 3140.689 + 719.480 = 3860.169
The difference between the sum and the all types combined is 
3888.993 - 3860.169 = 28.824, which is the likelihood ratio chi square statistic for the null hypothesis
degrees of freedom is (4 + 4)(from 2 seperate models) - (4)(from the combined model) = 4*/

title "test for beta_j = beta cross all j";
data test;
	p = 1 - CDF('CHISQUARE', 28.824, 4);
run;

proc print data=test;
run;

/*comments to be deleted:*/
/*p value <0.0001 and we reject the null hypothesis that the coefficients are all equal across event types.*/
/*the results are not surprising because death before relapse is unlikely to have the same determinants as 
no response or relapse.*/
/*three quick comments here:
1: Above test is valid based on the breslow method of handling ties. If other methods are used, for example, efron
we need to use the combine dataset created earlier, and stratify on the event type. detail see allison
2. If somehow the above test ended up fail to reject, the the next test we would be interested in is to see whether 
beta = 0 or not. Then we can go back to look at the global test for beta = 0 when we consider all event types together.
3. we can construct test statistics for hypothesis about coeffieicnets for specific covariates.

For age group:
(0.41908- 1.87145)^2/([0.13567]^2 + [0.26520]^2) = 23.77102
For hgb::
(0.00230 - 0.00162)^2/((0.00406)^2 + (0.00812)^2)= 0.0056
For clinical stage:
(0.48191 - 0.21985)^2/((0.13095)^2 + (0.28336)^2)= 0.7048
For chemotherapy:
(-0.32457+ 0.09558)^2/((0.16639)^2 + (0.35714)^2)= 0.3378
*/
/*quick comment here for the test above, some may be tempted to ask that we may need a covariance term on the denominator
of test statistic, since we do not have independent groups here (we are using all 541 patients in both models).
However it is not an issue here, since the likelihood function fctors into distinct likelihood for each event
type, and the parameter estimates for each event type are asymptotically independent of the parameter estimates for all 
other event types.(cite Allison)*/
title "test for individual regression coefficient between models";
data test2;
	p1 = 1 - CDF('CHISQUARE', 23.7102, 1);
	p2 = 1 - CDF('CHISQUARE', 0.0056, 1);
	p3 = 1 - CDF('CHISQUARE', 0.7048, 1);
	p4 = 1 - CDF('CHISQUARE', 0.3378, 1);
run;

proc print data=test2;
run;
/*comments to delete*/
/*we have significant statistical justification for conclude that the coefficients for age group are different
between the two models*/
/*for other three covariates, we do not have enough evidence to support the conclusion that the coefficients are
different.(p values: <0.0001, 0.94, 0.40, 0.56)*/
/*we may want to further test whether the three covariates are equal to 0, given that we found no reason to reject that
they are different in the two models*/
/*For hgb:
0.3196 + 0.0399 = 0.3595
For clinical stage:
13.5429 + 0.6020 = 14.1449
For chemotherapy:
3.8049 + 0.0716 = 3.8765*/
title "test for individual regression coefficients to see if they are 0";
data test3;
	p1 = 1 - CDF('CHISQUARE', 0.3595, 2);
	p2 = 1 - CDF('CHISQUARE', 14.1449, 2);
	p3 = 1 - CDF('CHISQUARE', 3.8765, 2);
run;
proc print data=test3;
run;
/*the p values are (0.84, <0.001, 0.14)*/
/*so we fail to reject that the coefficients for hgb and chemotherapy are 0, and reject the null hypothesis that
the coefficient for clinical stage is 0.*/



/*Accelerated Failure Time Models*/

/*exclude covariates that are not significant in any of those previous cox model*/

/*exponential model*/
title "exponential model for event of interest";
proc lifereg data=follicular2;
	model dftime*evcens(0) = a clinstg/dist = exponential;
run;
title "exponential model for competing risk";
proc lifereg data=follicular2;
	model dftime*crcens(0) = a clinstg/dist = exponential;
run;

/*weibull model*/
title "weibull model for event of interest";
proc lifereg data=follicular2;
	model dftime*evcens(0) = a clinstg/dist = weibull;
run;
title "weibull model for competing risk";
proc lifereg data=follicular2;
	model dftime*crcens(0) = a clinstg/dist = weibull;
run;

/*generalized gamma model*/
title "generalized gamma model for event of interest";
proc lifereg data=follicular2;
	model dftime*evcens(0) = a clinstg/dist = gamma;
run;
title "generalized gamma model for competing risk";
proc lifereg data=follicular2;
	model dftime*crcens(0) = a clinstg/dist = gamma;
run;

/*log normal model*/
title "log normal model for event of interest";
proc lifereg data=follicular2;
	model dftime*evcens(0) = a clinstg/dist = lnormal;
run;
title "log normal model for competing risk";
proc lifereg data=follicular2;
	model dftime*crcens(0) = a clinstg/dist = lnormal;
run;

/*log logistic model*/
title "log logistic model for event of interest";
proc lifereg data=follicular2;
	model dftime*evcens(0) = a clinstg/dist = llogistic;
run;
title "log logistic model for competing risk";
proc lifereg data=follicular2;
	model dftime*crcens(0) = a clinstg/dist = llogistic;
run;

/*comment to be deleted:*/
/*a table for -2log-likelihood:
				event of interest		competing risk
exponential        1825.207          	  436.588						
weibull 		   1673.698               415.013
gamma			   1673.695               413.606
lognormal		   1700.212               425.910
log logistic       1673.949               419.122
*/
/*a table for AIC
				event of interest        competing risk
exponential		   1831.207			      442.588
weibull			   1681.698				  423.013
gamma			   1683.695				  423.606
lognormal		   1708.212				  433.910
log logistic	   1681.949				  427.122
*/	
/*a table for BIC
				 event of iterest		 competing risk
exponential		   1844.087			      455.468
weibull			   1698.872				  440.187
gamma			   1705.162				  445.073
lognormal		   1725.386				  451.083
log logistic	   1699.122				  444.296
*/

/*comments to be deleted
For events of interest(relapse or no response to treatment)
exponential model should be rejected. The test on scale = 1 has a highly significant p value(<0.0000001)
, also the confidence interval for the scale parameter from the output of weibull model is (1.6147, 1.9965) which does
not include 1.
The goodness of fit test between weibull and generalized gamma has a chi-square test statistic with degree of freedom 1:
(1673.698 - 1673.695) = 0.003, which gives a p value of 0.96 
and it highly insignificant. Among all 5 models the weibull model has the smallest AIC
and BIC value as well. So we will be in favor of using Weibull model here.*/
/*comments to be deleted
For competing risk(death before relapse)
exponential model should also be reject. The test on sclae = 1 has a highly significant p value(<0.0000001),
also the confidence interval for the scale parameter form the output of weibull model is (0.5451, 0.7621), which does not
include 1. 
The goodness of fit test between weibull and generalized gamma has a chi-square test statistic with degree of freedom 1:
(415.013 - 413.606) = 1.407, which gives a p value of 0.24 and is not significant. So between weibull and generalized gamma
we are in favor of Weibull. Also weibull model has the smallest AIC and BIC among all five models, so clearly we will be
in favor of weibul model here.*/

/*For the event of interest scale parameter estimate is 1.796, using the transformation 1/(1.796)- 1 = -0.44, we got 
the coefficient of log t in the equivalent proportional hazards model. This result indicate that the hazard of treatment 
failure(relapse or no response) decreases with time . On the othe hand, for death before relapse, we got
1/0.6445 - 1 = 0.55 and it indicates that the hazard of death without relapse increases with time.*/

/*the next step is to construct tests of hypothesis about equality of coefficients across different type of events
we could have used the same approach as in cox model to test on the individual coefficients. But we take a different 
approach here instead. For theoretical model, see 225 Allison*/

title "test of difference on regression coefficients between models";
data follicular3;
	set follicular2;
	ldftime = log(dftime);
run;
proc logistic data=follicular3;
	where cens = 1 OR cens = 2;
	class a(ref = '0')/param = glm;
	/*specify the death as reference category, so the event of interest is in the event category*/
	model cens(ref = '2') = ldftime a clinstg;
run;
/*comments to be deleted*/
/*we can interpret each of the coefficients in the output as an estimate of the difference between corresponding
coefficients in the two Weibull models. There are highly sigificant differences in the coefficients for age group, 
log of time from diagnosis to first failure(no response, relapse or death). The test for ldftime is equivalent to
a test of whether the scale parameters are the same in the accelerated failure time version of the model
The null hypothesis that all the corresponding coefficients are equal in the two Weibull models is equivalent to the hypothesis that all the 
coefficients in the implied logit model are 0. That hypothesis is rejected if we look at the output.*/

/*Other Approach*/

/*the issue of non-independence between different types of events*/

/*1. Conditional Process Approach*/
/*P(T = t, J = j) = P(T = t)P(J = j|T = t)*/

/*Step 1. For the second term (the conditional probability), we could use the logistic model from above*/
/*Given that event happens (either no response or relapse, or death before response), the patients above age 65
only has about 25% odds of experiencing event of interest, */

/*Step 2. We still need a model for timing of event*/
/*here we also removed chemo and hgb which are not significant in some of those previous models*/
proc phreg data=follicular2;
	class a(ref = '0') clinstg(ref = '1');
	model dftime*cens(0) = a clinstg;
run;
/*comments to be deleted:*/
/*from the output, we can interpret that patients who are above age 65 have about twice as much risk of 
experiencing treatment failure(by means of either no response or relapse, or death before relapse).
also, patients who are at clinical stage 2 have about 50% more risk of experiencing treatment failure.*/

