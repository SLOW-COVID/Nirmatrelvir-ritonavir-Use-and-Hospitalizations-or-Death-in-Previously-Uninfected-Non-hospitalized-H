/* cap input rows for the captured run */
options obs=100;

/* mock analysis table standing in for table2, which the repo does not include */
data table2;
  length group1 $7;
  call streaminit(7);
  do i=1 to 90;
    group1=ifc(mod(i,2)=0,'NMV/r','Control');
    age=30+mod(i*7,50);
    incident = (rand('uniform') < ifn(group1='NMV/r',0.35,0.5));
    output;
  end;
  drop i;
run;
