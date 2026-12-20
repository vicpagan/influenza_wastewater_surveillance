#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sam.h"

/**
 * @brief 
 * 
 * @param flag_value 
 * @return int 
 */
int parse_sam_flags(int flag_value)
{
	if (flag_value & (1 << 2))
    {
        // read was not mapped
        return -1;
    }
    else if (flag_value & (1 << 3))
    {
        // read was mapped, but mate was not mapped
        return 2;
    }
    else
    {
        // 1 if this is first read in pair, 0 if this is second read in pair
        return (flag_value & (1 << 6)) != 0;
    }
}

/**
 * @brief 
 * 
 * @param working_dir 
 * @param using_paired_end_reads 
 * @return SAMResults 
 */
SAMResults read_in_sam_results(char *working_dir, int using_paired_end_reads)
{
	int i, sam_line_idx;
	char buffer[FASTA_MAXLINE];

	SAMResults sam_results_str;

	char sam_filepath[4096];
	sprintf(sam_filepath, "%s/aligned_reads.sam", working_dir);

	gzFile sam_results_file;
	if ((sam_results_file = gzopen(sam_filepath, "r")) == (gzFile)NULL)
	{
		fprintf(stderr, "SAM results file '%s' could not be opened.\n", sam_filepath);
		exit(1);
	}

	int num_sam_lines = 0;
	int max_sam_line_length = 0;

	while (gzgets(sam_results_file, buffer, FASTA_MAXLINE) != NULL)
	{
		if (buffer[0] != '@')
		{
			int sam_line_length = 0;
			for (i = 0; buffer[i] != '\n'; i++)
			{
				sam_line_length++;
			}

			if (sam_line_length > max_sam_line_length)
			{
				max_sam_line_length = sam_line_length;
			}

			num_sam_lines++;
		}
	}

	sam_results_str.num_sam_lines = num_sam_lines;
	sam_results_str.max_sam_line_length = max_sam_line_length;

	sam_results_str.sam_results = (char **)malloc(sam_results_str.num_sam_lines * sizeof(char *));
	for (i = 0; i < sam_results_str.num_sam_lines; i++)
	{
		sam_results_str.sam_results[i] = (char *)calloc((max_sam_line_length + 1), sizeof(char));
	}

	gzrewind(sam_results_file);

	i = 0;
	while (gzgets(sam_results_file, buffer, FASTA_MAXLINE) != NULL)
	{
		if (buffer[0] != '@')
		{
			buffer[strcspn(buffer, "\r\n")] = '\0';
			strcpy(sam_results_str.sam_results[i], buffer);
			i++;
		}
	}

	gzclose(sam_results_file);

	int lines_per_read = 1;
	if (using_paired_end_reads)
	{
		lines_per_read = 2;
	}

	int num_kept_lines = 0;
	for (sam_line_idx = 0; sam_line_idx < sam_results_str.num_sam_lines; sam_line_idx += lines_per_read)
	{
		const char *first_tab_read_1 = strchr(sam_results_str.sam_results[sam_line_idx], '\t');
		int parsed_sam_flags_read_1 = parse_sam_flags(atoi(first_tab_read_1 + 1));

		int read_1_aligned = 0;
		if (parsed_sam_flags_read_1 != -1)
		{
			read_1_aligned = 1;
		}

		int read_2_aligned = 0;
		if (using_paired_end_reads)
		{
			const char *first_tab_read_2 = strchr(sam_results_str.sam_results[sam_line_idx + 1], '\t');
			int parsed_sam_flags_read_2 = parse_sam_flags(atoi(first_tab_read_2 + 1));
			if (parsed_sam_flags_read_2 != -1)
			{
				read_2_aligned = 1;
			}
		}

		if (!read_1_aligned && !read_2_aligned)
		{
			for (i = 0; i < lines_per_read; i++)
			{
				free(sam_results_str.sam_results[sam_line_idx + i]);
			}
		}
		else
		{
			if (num_kept_lines != sam_line_idx)
			{
				for (i = 0; i < lines_per_read; i++)
				{
					sam_results_str.sam_results[num_kept_lines + i] = sam_results_str.sam_results[sam_line_idx + i];
				}
			}
			num_kept_lines += lines_per_read;
		}
	}

	printf("Input number of reads = %d\n", sam_results_str.num_sam_lines);
	printf("Number of reads kept = %d\n", num_kept_lines);

	if (num_kept_lines == 0)
	{
		fprintf(stderr, "Error: no reads aligned to any reference strain.\n");
		exit(1);
	}

	sam_results_str.sam_results = realloc(sam_results_str.sam_results, num_kept_lines * sizeof(char *));
	sam_results_str.num_sam_lines = num_kept_lines;

	return sam_results_str;
}
