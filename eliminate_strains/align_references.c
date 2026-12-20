#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <ctype.h>
#include <zlib.h>

#include "align_references.h"
#include "external/hashmap.h"

/**
 * @brief 
 * 
 * @param non_imputed_positions_filepath 
 * @param sam_results_str 
 * @return ReferencesData 
 */
ReferencesData align_references(char *non_imputed_positions_filepath, SAMResults sam_results_str)
{
	int i, ref_idx, sam_line_idx, site_idx;

	char buffer[FASTA_MAXLINE * 10]; // 10 is the max number of digits of each 32-bit integer in base-10

	ReferencesData references_data_str;
	references_data_str.sam_results_str = sam_results_str;
	references_data_str.sam_line_reference_indexes = (int *)malloc(sam_results_str.num_sam_lines * sizeof(int));
	references_data_str.reference_names = NULL;
	references_data_str.num_references = 0;

	// the reference strains are the strains that the reads aligned to
	// reference name -> its index
	int *reference_indexes = (int *)malloc(sam_results_str.num_sam_lines * sizeof(int));
	HASHMAP(char, int) hashmap;
	hashmap_init(&hashmap, hashmap_hash_string, strcmp);

	char *copy = (char *)malloc((sam_results_str.max_sam_line_length + 1) * sizeof(char));
	char *sam_fields[11];

	for (sam_line_idx = 0; sam_line_idx < sam_results_str.num_sam_lines; sam_line_idx++)
	{
		strcpy(copy, sam_results_str.sam_results[sam_line_idx]);

		char *token = strtok(copy, "\t");

		i = 0;
		while (token != NULL && i < 11)
		{
			sam_fields[i] = token;
			i++;
			token = strtok(NULL, "\t");
		}

		char *current_reference_name = sam_fields[2];

		if (strcmp(current_reference_name, "*") == 0)
		{
			references_data_str.sam_line_reference_indexes[sam_line_idx] = -1;
		}
		else
		{
			int *reference_index = hashmap_get(&hashmap, current_reference_name);
			if (reference_index == NULL)
			{
				ref_idx = references_data_str.num_references;
				references_data_str.reference_names = (char **)realloc(references_data_str.reference_names, (ref_idx + 1) * sizeof(char *));
				references_data_str.reference_names[ref_idx] = strdup(current_reference_name);
				references_data_str.num_references++;

				reference_index = &reference_indexes[ref_idx];
				*reference_index = ref_idx;
				hashmap_put(&hashmap, references_data_str.reference_names[ref_idx], reference_index);
			}
			references_data_str.sam_line_reference_indexes[sam_line_idx] = *reference_index;
		}
	}
	free(copy);

	int num_references = references_data_str.num_references;
	references_data_str.references_to_msa_positions = (int **)calloc(num_references, sizeof(int *));
	references_data_str.reference_sequence_lengths = (int *)calloc(num_references, sizeof(int));

	// read in the non-imputed positions of the reference strains
	gzFile non_imputed_positions_file;
	if ((non_imputed_positions_file = gzopen(non_imputed_positions_filepath, "r")) == (gzFile)NULL)
	{
		fprintf(stderr, "Error! Cannot open non-imputed positions file.\n");
		exit(1);
	}

	int num_processed_strains = 0;
	ref_idx = -1;
	while (num_processed_strains < num_references && gzgets(non_imputed_positions_file, buffer, FASTA_MAXLINE * 10) != NULL)
	{
		buffer[strcspn(buffer, "\r\n")] = '\0';
		if (buffer[0] == '>')
		{
			ref_idx = -1;
			int *reference_index = hashmap_get(&hashmap, buffer + 1);
			if (reference_index != NULL && references_data_str.references_to_msa_positions[*reference_index] == NULL)
			{
				ref_idx = *reference_index;
			}
		}
		else
		{
			if (ref_idx != -1)
			{
				int num_positions = 1;
				for (i = 0; buffer[i] != '\0'; i++)
				{
					if (buffer[i] == ',')
					{
						num_positions++;
					}
				}
				references_data_str.references_to_msa_positions[ref_idx] = (int *)malloc(num_positions * sizeof(int));
				memset(references_data_str.references_to_msa_positions[ref_idx], -1, num_positions * sizeof(int));

				char *delim = strtok(buffer, ",");
				site_idx = 0;
				while (delim != NULL)
				{
					references_data_str.references_to_msa_positions[ref_idx][site_idx] = atoi(delim);
					delim = strtok(NULL, ",");
					site_idx++;
				}
				references_data_str.reference_sequence_lengths[ref_idx] = site_idx;

				num_processed_strains++;
				ref_idx = -1;
			}
		}
	}
	gzclose(non_imputed_positions_file);

	for (ref_idx = 0; ref_idx < num_references; ref_idx++)
	{
		if (references_data_str.references_to_msa_positions[ref_idx] == NULL)
		{
			fprintf(stderr, "Error: Could not find reference '%s' in non-imputed positions file '%s'.\n", references_data_str.reference_names[ref_idx], non_imputed_positions_filepath);
			exit(1);
		}
	}

	hashmap_cleanup(&hashmap);
	free(reference_indexes);

	return references_data_str;
}
