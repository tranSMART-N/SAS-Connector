/* Bundle t001: tm_datasetToDelimitedString from tranSMARTSASConnector.sas
   (tranSMART-N/SAS-Connector), byte-identical to the upstream macro body.
   This utility macro converts a column of a SAS data set into a single
   delimited macro-variable string -- used throughout the connector to
   build "IN (...)" clauses for the Oracle queries it issues. It needs no
   external database, so it runs here completely unmodified. What follows
   after the macro definition is a small caller we wrote, exercising it
   against a mock STUDYLIST data set of the shape the connector's own
   macros pass in (a single character column named STUDYCODE). */

%macro tm_datasetToDelimitedString(var=css, column=, dataset=, delimiter=',', distinct=false) / store;

		%if %sysevalf(%superq(dataset)=,boolean) %then
			%do;
				%put No data set provided to convert to string;
			%return;
			%end;

		/* If no column provided, use the first. */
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

/* --- caller (jenner-check) --- */

data work.studylist;
	length STUDYCODE $12;
	input STUDYCODE $;
	datalines;
GSE1000
GSE1000
GSE2048
GSE3391
GSE3391
GSE4712
;
run;

%let css = ;
%tm_datasetToDelimitedString(var=css, column=STUDYCODE, dataset=work.studylist, delimiter=%str(', '), distinct=true);

%put NOTE: distinct study code list = &css;

data work.check;
	length css_out $200;
	css_out = "&css";
	output;
run;

proc print data=work.check noobs;
	title "tm_datasetToDelimitedString: distinct STUDYCODE values";
run;
