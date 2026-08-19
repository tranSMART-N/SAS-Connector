/* Bundle t004: tm_listSearchTerms from tranSMARTSASConnector.sas
   (tranSMART-N/SAS-Connector), byte-identical to the upstream macro body.

   tm_listSearchTerms looks up tranSMART's controlled-vocabulary search
   terms (SEARCH_KEYWORD_TERM / SEARCH_KEYWORD) by keyword and, optionally,
   data category -- the lookup behind tranSMART's gene/pathway/signature
   search UI. It builds its WHERE clause conditionally (the category
   filter is only appended when a category was actually passed in, via
   %sysevalf(%superq(category)=,boolean)) and uppercases both inputs with
   %qupcase before building the LIKE pattern. The real %tm_query (lines
   997-1005 of the upstream file) opens "CONNECT TO ORACLE(...)", which
   needs a live tranSMART database and cannot run here. Everything else
   -- the %qupcase'ing, the conditional WHERE-clause assembly, the
   wildcard LIKE pattern -- is the connector's own logic and runs
   unmodified.

   In place of the real %tm_query, this bundle substitutes a mock that
   returns fixed local sample data shaped like the SEARCH_KEYWORD_TERM /
   SEARCH_KEYWORD join tm_listSearchTerms issues, so both the with- and
   without-category call shapes can be exercised. */

/* mock replacing the real %tm_query (which does CONNECT TO ORACLE) --
   returns canned keyword/rank/category rows shaped like the
   SEARCH_KEYWORD_TERM join tm_listSearchTerms issues; the mock inspects
   the assembled SQL for the AND sk.data_Category=... clause so the two
   call shapes (with/without a category filter) return visibly different
   rows, exercising tm_listSearchTerms' conditional WHERE-clause logic
   rather than just its shape */
%macro tm_query(out=out, sql=, debug=false) / store;
	%if &debug=true %then %put TM running SQL (mocked): &sql;
	data work.terms_full;
		length KEYWORD_TERM $20 RANK 8 DATA_CATEGORY $12;
		input KEYWORD_TERM $ RANK DATA_CATEGORY $;
		datalines;
BRCA1 1 GENE
BRCA2 2 GENE
BREAST_CANCER 3 DISEASE
;
	run;
	%if %index(&sql, %str(data_Category = 'GENE')) %then
		%do;
			data &out;
				set work.terms_full;
				where DATA_CATEGORY = "GENE";
			run;
		%end;
	%else
		%do;
			data &out;
				set work.terms_full;
			run;
		%end;
%mend tm_query;

%macro tm_listSearchTerms(out=searchtermlist, search= , category=, debug=false) / store;
	%let wildcard = %;
	%let quote = %str(%');
	%let search = %qupcase(&search);
	%let category = %qupcase(&category);
	%let sql = SELECT DISTINCT skt.keyword_Term, skt.rank, sk.data_category FROM SEARCH_KEYWORD_TERM skt join SEARCHAPP.search_keyword sk on skt.search_keyword_id = sk.search_keyword_id WHERE skt.keyword_Term LIKE(&quote.&search.&wildcard.&quote.);
	/* Note no wildcard at start of search term */
	%if %sysevalf(%superq(category)=,boolean) %then
		%do;
		%end;
	%else
		%do;
			%let sql = &sql AND sk.data_Category = &quote.&category.&quote.;
		%end;
	%if &debug=true %then %put &sql;

    %tm_query(out=&out, sql=(&sql), debug=&debug);

%mend tm_listSearchTerms;

/* --- caller (jenner-check) --- */

%tm_listSearchTerms(out=work.terms_all, search=BR, debug=true);
%tm_listSearchTerms(out=work.terms_gene, search=BR, category=gene, debug=true);

data work.terms_all;
	set work.terms_all;
	query_variant = "no category filter";
run;

data work.terms_gene;
	set work.terms_gene;
	query_variant = "category=gene";
run;

data work.combined;
	set work.terms_all work.terms_gene;
run;

proc sort data=work.combined;
	by query_variant KEYWORD_TERM;
run;

proc print data=work.combined noobs;
	title "tm_listSearchTerms: with and without a category filter";
run;
