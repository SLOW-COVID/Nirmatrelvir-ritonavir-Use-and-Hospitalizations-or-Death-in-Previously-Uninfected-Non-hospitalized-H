%macro continue(name);
data table2;set table01;keep ScrSSN &name. group1;where &name. ne .;run;
proc means data=table2 MAXDEC=1 n median p25 p75;var &name.;class group1;run;
data table21;set table11;keep ScrSSN &name. group1;where &name. ne .;run;
proc means data=table21 MAXDEC=1 n median p25 p75;var &name.;class group1;run;
%mend continue;

%macro nocontinue(var);
data table2;set table01;keep ScrSSN &var. group1;run;
proc freq  data=table2;table &var.*group1 / norow nopercent;run;
data table12;set table11;keep ScrSSN &var. group1;run;
proc freq  data=table12;table &var.*group1 / norow nopercent;run;
%mend nocontinue;

/* calls added for this bundle */
%continue(age);
%continue(bmi);
%nocontinue(sex);
%nocontinue(vacci);
