DAta ex;
  Set paper.prep2;
  If ghi_recurrence_scoren=. then rs=0;
  Else rs=1;
  If rs=0 then chemo0=c13;
  If rs=1 then chemo1=c13;
  if 0 <= ghi_recurrence_scoren <= 18 then ghi = 1;
  if 18 < ghi_recurrence_scoren <= 30 then ghi = 2;
  if ghi_recurrence_scoren > 30 then ghi=3;
  If comrb>2 then comrb=2;
  drop inghi;
Run;


Data ex;
Set ex;
keep age_survey comrb chemo0 chemo1 size ncode grade race  high_risk  
insgroup education2 m6 k5 ghi rs study_id chemo0 chemo1 site27;
Run;

Proc sort data=ex;
	by study_id;
run; 

**********************Check amount of missigness*********************************;
Proc means data=ex;
	var age_survey comrb  chemo0 chemo1 ghi size ncode grade race  
		high_risk insgroup education2 m6 k5 rs ghi;
Run;
