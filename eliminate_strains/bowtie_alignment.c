#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "bowtie_alignment.h"
#include "global.h"

/**
 * @brief 
 * 
 * @param non_imputed_sequences_filepath 
 * @param bowtie2_indexes_dir 
 * @param single_end_filepath 
 * @param forward_end_filepath 
 * @param reverse_end_filepath 
 * @param working_dir 
 * @param using_paired_end_reads 
 * @param using_fasta_format 
 * @param num_threads 
 * @param verbose 
 */
void perform_bowtie_alignment(char *non_imputed_sequences_filepath, char *bowtie2_indexes_dir, char *single_end_filepath, char *forward_end_filepath, char *reverse_end_filepath, char *working_dir, int using_paired_end_reads, int using_fasta_format, int num_threads, int verbose)
{
	char *buffer = (char *)calloc(FASTA_MAXLINE, sizeof(char));

	char quiet_flag[16];
	if (verbose)
	{
		strcpy(quiet_flag, "");
	}
	else
	{
		strcpy(quiet_flag, " --quiet");
	}

	char index_prefix[4096];
	char index_check_path[4128];
	char large_index_check_path[4128];
	char sam_filepath[4096];

	// bowtie2 index prefix: <bowtie2_indexes_directory>/non_imputed_sequences_index
	sprintf(index_prefix, "%s/non_imputed_sequences_index", bowtie2_indexes_dir);

	// bowtie2 index check filepath: <bowtie2_indexes_directory>/non_imputed_sequences_index.1.bt2 (.1.bt2l for a large index)
	sprintf(index_check_path, "%s.1.bt2", index_prefix);
	sprintf(large_index_check_path, "%s.1.bt2l", index_prefix);

	// SAM file output filepath: <working_dir>/aligned_reads.sam
	sprintf(sam_filepath, "%s/aligned_reads.sam", working_dir);

	// the non-imputed sequences are only read when the index has to be built
	if (access(index_check_path, F_OK) != 0 && access(large_index_check_path, F_OK) != 0)
	{
		printf("Bowtie2 index not built for the non-imputed sequences of all strains. Building now...\n");

		sprintf(buffer, "bowtie2-build%s --threads %d -f %s %s", quiet_flag, num_threads, non_imputed_sequences_filepath, index_prefix);
		if (!verbose)
		{
			strcat(buffer, " > /dev/null");
		}
		if (system(buffer) != 0)
		{
			fprintf(stderr, "Error! Could not build Bowtie2 index from '%s'. Delete any '%s.*' files before running again.\n", non_imputed_sequences_filepath, index_prefix);
			exit(1);
		}
	}

	// NOTE: only the best alignment of each read is used
	if (using_paired_end_reads && using_fasta_format)
	{
		sprintf(buffer, "bowtie2%s -f -p %d --reorder -x %s -1 %s -2 %s -S %s", quiet_flag, num_threads, index_prefix, forward_end_filepath, reverse_end_filepath, sam_filepath);
	}
	else if (!using_paired_end_reads && using_fasta_format)
	{
		sprintf(buffer, "bowtie2%s -f -p %d --reorder -x %s -U %s -S %s", quiet_flag, num_threads, index_prefix, single_end_filepath, sam_filepath);
	}
	else if (using_paired_end_reads && !using_fasta_format)
	{
		sprintf(buffer, "bowtie2%s -p %d --reorder -x %s -1 %s -2 %s -S %s", quiet_flag, num_threads, index_prefix, forward_end_filepath, reverse_end_filepath, sam_filepath);
	}
	else
	{
		sprintf(buffer, "bowtie2%s -p %d --reorder -x %s -U %s -S %s", quiet_flag, num_threads, index_prefix, single_end_filepath, sam_filepath);
	}
	if (system(buffer) != 0)
	{
		fprintf(stderr, "Error! Bowtie2 alignment failed. The command was:\n%s\n", buffer);
		exit(1);
	}

	free(buffer);
}
