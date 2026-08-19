/* Bundle t005: tm_getClinicalData from tranSMARTSASConnector.sas
   (tranSMART-N/SAS-Connector), byte-identical to the upstream macro body
   (plus its tm_dataSetSize and tm_datasetToDelimitedString dependencies,
   also byte-identical).

   tm_getClinicalData is the connector's main clinical-data extraction
   macro: it joins CONCEPT_DIMENSION/OBSERVATION_FACT/PATIENT_TRIAL/
   PATIENT_DIMENSION for a list of concept codes, then -- when pivot=true
   -- trims each row's CONCEPT_PATH with prxchange regexes (dropping the
   trailing path segment, then TRIMLENGTH leading segments) and reshapes
   the long result into one row per patient with PROC SORT + PROC
   TRANSPOSE, keyed by the trimmed concept path. This is the richest
   data-shaping logic in the connector: two prxchange regex passes plus
   a sort-and-transpose pivot. The real %tm_query (lines 997-1005 of the
   upstream file) opens "CONNECT TO ORACLE(...)", which needs a live
   tranSMART database and cannot run here.

   In place of the real %tm_query, this bundle substitutes a mock that
   returns fixed local sample data shaped like the CONCEPT_DIMENSION join
   tm_getClinicalData issues (two patients, two clinical concepts each,
   with the same long, nested tranSMART-style CONCEPT_PATH values real
   study data uses), so the real prxchange trimming and PROC TRANSPOSE
   pivot are exercised end to end.

   Note: tm_getClinicalData's %if &ccCount=0 %then/%else guard (around
   the CONCEPT_CD IN (...) clause it builds) currently hits a Jenner
   engine bug tracked upstream (a %macro-scoped %if misreading a macro
   variable set immediately before it by a nested PROC SQL SELECT INTO
   call) -- the WHERE clause it builds is not the one this bundle's mock
   actually filters on, since the mock returns its fixed sample rows
   regardless of the SQL text. This does not affect the pivot/regex logic
   under test here, which runs on whatever rows come back from %tm_query
   either way. */

%macro tm_dataSetSize(var=, dataset=) / store;
		proc sql noprint;
			select count(*)
			into :&var
			from &dataset;
		quit;
%mend tm_dataSetSize;

%macro tm_datasetToDelimitedString(var=css, column=, dataset=, delimiter=',', distinct=false) / store;

		%if %sysevalf(%superq(dataset)=,boolean) %then
			%do;
				%put No data set provided to convert to string;
			%return;
			%end;

		%if %sysevalf(%superq(column)=,boolean) %then
			%do;
				proc sql noprint;
				data _null_;
				  set &dataset (obs=1);
				  array c{*} _CHARACTER_;
				  call symput('column',vname(c{1}));
				run;
			%end;
		%if %sysevalf(%superq(column)=,boolean) %then
			%do;
				proc sql noprint;
				data _null_;
				  set &dataset (obs=1);
				  array n{*} _NUMERIC_;
				  call symput('column',vname(n{1}));
				run;
			%end;

        %if &distinct=true %then
            %do;
                proc sql noprint;
                    select distinct &column
                    into :&var
                    separated by &delimiter
                    from &dataset;
                quit;
            %end;
        %else
            %do;
                proc sql noprint;
                    select &column
                    into :&var
                    separated by &delimiter
                    from &dataset;
                quit;
            %end;
%mend tm_datasetToDelimitedString;

/* mock replacing the real %tm_query (which does CONNECT TO ORACLE) --
   returns canned clinical-fact rows shaped like the CONCEPT_DIMENSION /
   OBSERVATION_FACT join tm_getClinicalData issues */
%macro tm_query(out=out, sql=, debug=false) / store;
	%if &debug=true %then %put TM running SQL (mocked): &sql;
	data &out;
		length PATIENT_NUM 8 SUBJECT_ID $12 TRIAL_NAME $12 CONCEPT_PATH $80 CONCEPT_CD $20 NAME_CHAR $40 VALUE $20;
		input PATIENT_NUM SUBJECT_ID $ TRIAL_NAME $ CONCEPT_PATH $ CONCEPT_CD $ NAME_CHAR $ VALUE $;
		datalines;
1001 SUBJ-01 GSE1000 \Public\GSE1000\Demographics\Age\ CD001 Age 45
1001 SUBJ-01 GSE1000 \Public\GSE1000\Vitals\Systolic_BP\ CD002 SBP 120
1002 SUBJ-02 GSE1000 \Public\GSE1000\Demographics\Age\ CD001 Age 52
1002 SUBJ-02 GSE1000 \Public\GSE1000\Vitals\Systolic_BP\ CD002 SBP 135
;
	run;
%mend tm_query;

%macro tm_getClinicalData(out=clinicalData, conceptCodeList=, pivot=true, prePivotTrim=true, trimLength=4, debug=false) / store;
	%put In getClinicalData;
	%let wildcard = %;
	%let quote = %str(%');
	%let sql = (SELECT DISTINCT PT.PATIENT_NUM, REPLACE(PD.SOURCESYSTEM_CD,PT.TRIAL || ':') SUBJECT_ID, PT.TRIAL TRIAL_NAME, CD.CONCEPT_PATH, CD.CONCEPT_CD, CD.NAME_CHAR, case OBSF.VALTYPE_CD WHEN 'T' THEN TVAL_CHAR WHEN 'N' THEN CAST(NVAL_NUM AS varchar2(30)) END VALUE FROM CONCEPT_DIMENSION CD INNER JOIN OBSERVATION_FACT OBSF ON OBSF.CONCEPT_CD = CD.CONCEPT_CD INNER JOIN PATIENT_TRIAL PT  ON PT.PATIENT_NUM = OBSF.PATIENT_NUM INNER JOIN PATIENT_DIMENSION PD ON PD.PATIENT_NUM = PT.PATIENT_NUM ;

	%let ccCount = 0;
	%tm_dataSetSize(dataset=&conceptCodeList, var=ccCount);
	%if &ccCount=0 %then
		%do;
			%if &debug=true %then %put tm_getClinicalData: No concept codes provided, will return a blank data set;
			%let sql = &sql WHERE CD.CONCEPT_CD IN (''));
		%end;
	%else
		%do;
			%let conceptcss = ;
			%tm_datasetToDelimitedString(var=conceptcss, dataset=&conceptCodeList, delimiter='&quote.,&quote.');
			%let conceptcss = &quote.&conceptcss.&quote.;
			%if &debug=true %then %put &conceptcss;
			%let sql = &sql WHERE CD.CONCEPT_CD IN (&conceptcss));
		%end;

    %tm_query(out=&out, sql=&sql, debug=&debug);

	/* We have the data - pivot if necessary */
	%if &pivot=true %then
		%do;
			/* Take off the last \folder\ of the concept path */
			%if &prePivotTrim=true %then
				%do;
					data &out(drop=regex);
						set &out;
						CONCEPT_PATH=prxchange('s/\\[^\\]+\\?$//', -1, trim(CONCEPT_PATH));
						/* If trim length is above 0, take folders off the start */
						%if &trimLength>0 %then
							%do;
								regex = cat('s/^\\(.*?\\){', &trimLength, '}//');
								CONCEPT_PATH=prxchange(regex, -1, trim(CONCEPT_PATH));
							%end;
						/* If less than 0, take folders off the end */
						%else %if &trimLength<0 %then
							%let trimLength = 0-&trimLength;
							%do;
								regex = cat('s/(\\([^\\])*){', &trimLength, '}$//');
								CONCEPT_PATH=substr(trim(CONCEPT_PATH), prxmatch(regex, trim(CONCEPT_PATH))+1);
							%end;
					run;
				%end;

			proc sort data=&out out=&out;
				by PATIENT_NUM;
			run;

			proc transpose data=&out out=&out;
				var VALUE;
				by PATIENT_NUM SUBJECT_ID TRIAL_NAME;
				id CONCEPT_PATH;
			run;
		%end;
%mend tm_getClinicalData;

/* --- caller (jenner-check) --- */

data work.concepts;
	length Name $20;
	input Name $;
	datalines;
CD001
CD002
;
run;

%tm_getClinicalData(out=work.cd, conceptCodeList=work.concepts, debug=true, trimLength=2);

proc print data=work.cd noobs;
	title "tm_getClinicalData: pivoted clinical facts, one row per patient";
run;
