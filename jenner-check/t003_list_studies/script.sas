/* Bundle t003: tm_listStudies from tranSMARTSASConnector.sas
   (tranSMART-N/SAS-Connector), byte-identical to the upstream macro body.

   tm_listStudies is the connector's study-discovery entry point: it
   builds a SQL SELECT against the i2b2 SOURCESYSTEM_CD/C_FULLNAME
   columns and hands it to %tm_query to run against the tranSMART/i2b2
   Oracle schema. The real %tm_query (lines 997-1005 of the upstream
   file) opens "CONNECT TO ORACLE(...)", which needs a live tranSMART
   database and cannot run here. Everything else -- the SQL string
   assembly (the SUBSTR/REGEXP_INSTR concept-path truncation, the
   SOURCESYSTEM_CD wildcard search) -- is the connector's own logic and
   runs unmodified.

   In place of the real %tm_query, this bundle substitutes a mock that
   returns fixed local sample data shaped like what the query in
   tm_listStudies would return, so the macro's real SQL-building and
   data-shaping code path is exercised end to end.

   tm_dataSetSize and tm_datasetToDelimitedString, the two utility
   macros tm_listStudies also calls when gex=true, are shipped as
   separate bundles (t001, t002) -- this bundle runs the gex=false path
   (the study/concept-path lookup itself), which is tm_listStudies'
   primary, always-exercised code path, so they are not redefined here. */

/* mock replacing the real %tm_query (which does CONNECT TO ORACLE) --
   returns canned sample rows shaped like the two queries tm_listStudies
   issues, keyed off which columns the caller's SQL string mentions */
%macro tm_query(out=out, sql=, debug=false) / store;
	%if &debug=true %then %put TM running SQL (mocked): &sql;
	%if %index(&sql, PROBE_COUNT) %then
		%do;
			data &out;
				length STUDYCODE $12 PROBE_COUNT 8;
				input STUDYCODE $ PROBE_COUNT;
				datalines;
GSE1000 542
GSE2048 318
;
			run;
		%end;
	%else
		%do;
			data &out;
				length STUDYCODE $12 CONCEPT_PATH $80;
				input STUDYCODE $ CONCEPT_PATH $;
				datalines;
GSE1000 \Public\GSE1000\
GSE2048 \Public\GSE2048\
GSE3391 \Public\GSE3391\
;
			run;
		%end;
%mend tm_query;

%macro tm_listStudies(out=studylist, search= , conceptsize=4, gex=false, debug=false) / store;
	%let wildcard = %;
	%let quote = %str(%');
	%let sql = (SELECT DISTINCT SOURCESYSTEM_CD as STUDYCODE, SUBSTR(C_FULLNAME,1,REGEXP_INSTR(C_FULLNAME,'\\',1,&conceptsize.)) as CONCEPT_PATH FROM I2B2 WHERE SOURCESYSTEM_CD LIKE (&quote.&wildcard.&search.&wildcard.&quote.) ORDER BY SOURCESYSTEM_CD);

    %tm_query(out=&out, sql=&sql, debug=&debug);

	%IF &gex=true %THEN %DO;
		%let dscount = 0;
		%tm_dataSetSize(var=dscount, dataset=&out);
		%IF &dscount = 0 %THEN
			%DO;
				%RETURN;
			%END;
		%ELSE
			%DO;
				%let css = ;
				%tm_datasetToDelimitedString(var=css, column=STUDYCODE, dataset=&out, delimiter='&quote.,&quote.', distinct=true);
				%let css = &quote.&css.&quote.;
			%END;

		%let sql = (SELECT COUNT (DISTINCT PROBESET_ID) AS PROBE_COUNT, TRIAL_NAME as STUDYCODE FROM deapp.de_subject_microarray_data WHERE TRIAL_NAME IN (&css.) GROUP BY TRIAL_NAME ORDER BY TRIAL_NAME);

        %tm_query(out=work.probeCounts, sql=&sql, debug=&debug);

		data &out;
			merge &out work.probecounts;
			by STUDYCODE;
		run;
	%END;
%mend tm_listStudies;

/* --- caller (jenner-check) --- */

%tm_listStudies(out=work.studies, search=GSE, gex=false, debug=true);

proc sort data=work.studies;
	by STUDYCODE;
run;

proc print data=work.studies noobs;
	title "tm_listStudies: study/concept-path list from the i2b2 query";
run;
