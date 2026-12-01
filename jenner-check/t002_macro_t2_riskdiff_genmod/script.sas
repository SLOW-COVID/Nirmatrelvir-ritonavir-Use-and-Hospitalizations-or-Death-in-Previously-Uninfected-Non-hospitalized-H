%macro t2(where);
data table;set table2;where &where.;run;
proc freq data=table;
title1 "&where.";
table group1*incident/nocol norow nopercent riskdiff (CL=(WALD));
run;
proc genmod data=table;
       class group1 (ref="Control");
       model incident(event='1') = group1 / dist=binomial link=identity;
       lsmeans group1 / diff cl;
       run;
%mend t2;

/* calls added for this bundle */
%t2(age>=0);
%t2(age<60);
