/* cap input rows for the captured run */
options obs=100;

/* mock cohort standing in for table01 / table11, which the repo does not include */
data table01;
  length ScrSSN 8 group1 $7 age 8 bmi 8 sex $1 vacci 8;
  do i=1 to 24;
    ScrSSN=1000+i;
    group1=ifc(mod(i,3)=0,'NMV/r','Control');
    age=40+mod(i*7,35); bmi=20+mod(i*3,15); sex=ifc(mod(i,2)=0,'F','M'); vacci=mod(i,3);
    output;
  end;
  drop i;
run;
data table11; set table01; if mod(ScrSSN,5)=0 then delete; run;
