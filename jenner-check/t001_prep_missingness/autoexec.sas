/* cap input rows for the captured run */
options obs=100;

/* stand-in for the study data that paper.prep2 holds on the author's drive */
libname paper '.';
data paper.prep2;
  input study_id age_survey comrb c13 ghi_recurrence_scoren size ncode grade race high_risk insgroup education2 m6 k5 site27 inghi;
  datalines;
1 55 0 1 12 1.2 1 2 1 0 1 3 1 2 1 1
2 62 1 0 . 2.5 2 3 2 1 2 2 0 3 0 0
3 48 3 1 25 0.9 1 1 1 0 1 4 1 4 1 1
4 70 2 0 35 3.1 3 3 3 1 2 1 0 1 0 1
5 51 0 1 . 1.8 2 2 1 0 1 3 1 2 1 0
6 66 1 0 18 2.2 1 2 2 0 2 2 0 3 0 1
7 59 4 1 31 4.0 3 3 1 1 1 4 1 5 1 1
8 44 0 0 . 1.1 1 1 1 0 1 3 1 4 0 0
9 73 2 0 22 2.9 2 2 2 1 2 2 0 2 1 1
10 57 1 1 . 1.5 1 2 1 0 1 3 1 3 0 0
11 61 0 0 14 0.8 1 1 3 0 1 4 1 4 1 1
12 68 3 1 40 3.6 3 3 2 1 2 1 0 1 0 1
;
run;
