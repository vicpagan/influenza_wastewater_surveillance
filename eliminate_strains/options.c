#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <getopt.h>

#include "options.h"

static struct option long_options[] =
{
	{"help", no_argument, 0, 'h'},
	{"MSA-filepath", required_argument, 0, 'i'},
	{"non-imputed-positions-filepath", required_argument, 0, 'p'},
	{"non-imputed-sequences-filepath", required_argument, 0, 'g'},
	{"bowtie2-indexes-dir", required_argument, 0, 'b'},
	{"output-dir", required_argument, 0, 'o'},
	{"paired", no_argument, 0, 'P'},
	{"max-num-reads", required_argument, 0, 'm'},
	{"single-end-filepath", required_argument, 0, '0'},
	{"forward-end-filepath", required_argument, 0, '1'},
	{"reverse-end-filepath", required_argument, 0, '2'},
	{"EM-error", required_argument, 0, 'e'},
	{"fasta", no_argument, 0, 'a'},
	{"llr", no_argument, 0, 'l'},
	{"num-top-strains-llr", required_argument, 0, 'z'},
	{"cores", required_argument, 0, 't'},
	{"no-read-sam", no_argument, 0, 'n'},
	{"working-dir", required_argument, 0, 'w'},
	{"verbose", no_argument, 0, 'v'},
	{"print-mismatch-matrix", no_argument, 0, 'd'},
	{0, 0, 0, 0}
};

// TODO: add the following line once problematic sites aspect is implemented
// -S, --problematic_sites_dir [REQUIRED,DIR]	Directory of lists of problematic sites\n
char usage[] = "\neliminate_strains [OPTIONS]\n\
	\n\
	-h, --help				\n\
	-i, --MSA-filepath [REQUIRED,FILE]		Filepath of MSA FASTA of influenza strains\n\
	-p, --non-imputed-positions-filepath [REQUIRED,FILE]		Filepath of the non-imputed positions for each strain within the MSA\n\
	-g, --non-imputed-sequences-filepath [REQUIRED,FILE]		Filepath of one FASTA with the non-imputed sequence of every strain. Read only when the Bowtie2 index has to be built\n\
	-b, --bowtie2-indexes-dir [REQUIRED,DIR]		Directory of the Bowtie2 index of all strains; a missing index is built from the -g file\n\
	-o, --output-dir [DIR]		Directory to place output files [default: .]\n\
	-w, --working-dir [DIR]		Directory for intermediate/working files [default: .]\n\
	-P, --paired		Using paired-reads\n\
	-m, --max-num-reads [int]		Maximum number of reads from the read file(s) to process [default: 100,000]\n\
	-0, --single-end-filepath [FILE]		Single-end reads\n\
	-1, --forward-end-filepath [FILE]		If using paired-reads, the forward reads file\n\
	-2, --reverse-end-filepath [FILE]		If using paired-reads, the reverse reads file\n\
	-e, --EM-error [decimal]		Error rate for EM algorithm (must be in the range (0.001, 1)) [default: 0.005]\n\
	-a, --fasta		Reads are in FASTA format [default: FASTQ]\n\
	-l, --llr		Perform the LLR procedure\n\
	-z, --num-top-strains-llr [int]		Number of highest proportion strains to calculate the per-strain LLR for [default: 10]\n\
	-t, --cores [int]		Number of cores [default: 1]\n\
	-n, --no-read-sam		Don't read in sam file to memory (currently not working)\n\
	-v, --verbose		Show verbose debug output from Bowtie2 commands\n\
	-d, --print-mismatch-matrix		Print out the contents of the computed mismatch matrix to the output directory\n\
	\n";

/**
 * @brief Prints the help/usage text to CLI
 * 
 */
void print_help_statement()
{
	printf("%s", &usage[0]);
	return;
}

/**
 * @brief Parses CLI arguments into an Options struct
 * 
 * @param argc arg count
 * @param argv arg vector
 * @param opt output options instance
 */
void parse_options(int argc, char **argv, Options *opt)
{
	int option_index, success;
	int c;
	if (argc == 1)
	{
		print_help_statement();
		exit(0);
	}

	opt->msa_filepath[0] = '\0';
	opt->non_imputed_positions_filepath[0] = '\0';
	opt->non_imputed_sequences_filepath[0] = '\0';
	opt->bowtie2_indexes_dir[0] = '\0';
	opt->single_end_filepath[0] = '\0';
	opt->forward_end_filepath[0] = '\0';
	opt->reverse_end_filepath[0] = '\0';

	while (1)
	{
		c = getopt_long(argc, argv, "hi:p:g:b:o:Pm:0:1:2:e:alz:t:nw:vd", long_options, &option_index);
		if (c == -1)
			break;
		switch (c)
		{
		case 'h':
			print_help_statement();
			exit(0);
			break;
		case 'P':
			opt->paired = 1;
			break;
		case 'a':
			opt->fasta_format = 1;
			break;
		case 'l':
			opt->llr = 1;
			break;
		case 'g':
			success = sscanf(optarg, "%s", opt->non_imputed_sequences_filepath);
			if (!success)
				fprintf(stderr, "Invalid non-imputed sequences filepath\n");
			break;
		case 'b':
			success = sscanf(optarg, "%s", opt->bowtie2_indexes_dir);
			if (!success)
				fprintf(stderr, "Invalid bowtie2 indexes directory\n");
			break;	
		case 'n':
			opt->no_read_bam = 1;
			break;
		case 'i':
			success = sscanf(optarg, "%s", opt->msa_filepath);
			if (!success)
				fprintf(stderr, "Invalid MSA filepath\n");
			break;
		case 'p':
			success = sscanf(optarg, "%s", opt->non_imputed_positions_filepath);
			if (!success)
				fprintf(stderr, "Invalid non-imputed positions filepath\n");
			break;	
		case '0':
			success = sscanf(optarg, "%s", opt->single_end_filepath);
			if (!success)
				fprintf(stderr, "Invalid FASTA filepath\n");
			break;
		case '1':
			success = sscanf(optarg, "%s", opt->forward_end_filepath);
			if (!success)
				fprintf(stderr, "Invalid FASTA filepath\n");
			break;
		case '2':
			success = sscanf(optarg, "%s", opt->reverse_end_filepath);
			if (!success)
				fprintf(stderr, "Invalid FASTA filepath\n");
			break;
		case 't':
			success = sscanf(optarg, "%d", &(opt->num_threads));
			if (!success)
				fprintf(stderr, "Invalid number of cores\n");
			break;
		case 'm':
			success = sscanf(optarg, "%d", &(opt->max_num_reads));
			if (!success)
				fprintf(stderr, "Invalid maximum number of reads to process\n");
			break;		
		case 'e':
			success = sscanf(optarg, "%lf", &(opt->em_error));
			if (!success)
				fprintf(stderr, "Invalid error rate\n");
			break;
		case 'o':
			success = sscanf(optarg, "%s", opt->output_dir);
			if (!success)
				fprintf(stderr, "Invalid output directory\n");
			break;
		case 'w':
			success = sscanf(optarg, "%s", opt->working_dir);
			if (!success)
				fprintf(stderr, "Invalid working directory\n");
			break;
		case 'v':
			opt->verbose = 1;
			break;
		case 'd':
			opt->print_mismatch_matrix = 1;
			break;
		case 'z':
			success = sscanf(optarg, "%d", &(opt->num_top_strains_llr));
			if (!success)
				fprintf(stderr, "Invalid number of top strains to compute LLR for\n");
			break;
		case '?':
			// unknown option (getopt has printed it)
			fprintf(stderr, "Run with -h for usage.\n");
			exit(1);
		}
	}

	if (opt->msa_filepath[0] == '\0' || opt->non_imputed_positions_filepath[0] == '\0' || opt->non_imputed_sequences_filepath[0] == '\0' || opt->bowtie2_indexes_dir[0] == '\0')
	{
		fprintf(stderr, "Error: -i, -p, -g and -b are required. Run with -h for usage.\n");
		exit(1);
	}
	if (optind < argc)
	{
		fprintf(stderr, "Error: unexpected argument '%s'. Run with -h for usage.\n", argv[optind]);
		exit(1);
	}
	if (opt->paired && (opt->forward_end_filepath[0] == '\0' || opt->reverse_end_filepath[0] == '\0'))
	{
		fprintf(stderr, "Error: -P requires both -1 and -2.\n");
		exit(1);
	}
	if (!opt->paired && opt->single_end_filepath[0] == '\0')
	{
		fprintf(stderr, "Error: single-end mode requires -0 (or use -P with -1 and -2 for paired reads).\n");
		exit(1);
	}
}