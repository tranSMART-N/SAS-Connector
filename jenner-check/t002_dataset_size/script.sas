/* Bundle t002: tm_dataSetSize from tranSMARTSASConnector.sas
   (tranSMART-N/SAS-Connector), byte-identical to the upstream macro body.
   This tiny utility wraps "select count(*)" into a macro variable and is
   used throughout the connector to short-circuit macros when a filter
   data set (e.g. a gene list or study list) comes back empty -- see
   tm_getClinicalMutationData's use of it around line 758. What follows
   the macro definition is a caller we wrote against a mock GENELIST
   data set of the same one-column shape the real macros pass in. */

%macro tm_dataSetSize(var=, dataset=) / store;
		proc sql noprint;
			select count(*)
			into :&var
			from &dataset;
		quit;
%mend tm_dataSetSize;

/* --- caller (jenner-check) --- */

data work.geneList;
	length Name $12;
	input Name $;
	datalines;
BRCA1
BRCA2
TP53
EGFR
KRAS
;
run;

%let geneLength = 0;
%tm_dataSetSize(var=geneLength, dataset=work.geneList);

%put NOTE: geneLength = &geneLength;

data work.emptyList;
	length Name $12;
	stop;
run;

%let emptyCount = -1;
%tm_dataSetSize(var=emptyCount, dataset=work.emptyList);

%put NOTE: emptyCount = &emptyCount;

data work.sizes;
	length label $20 n 8;
	label = "geneList"; n = &geneLength; output;
	label = "emptyList"; n = &emptyCount; output;
run;

proc print data=work.sizes noobs;
	title "tm_dataSetSize: row counts";
run;
