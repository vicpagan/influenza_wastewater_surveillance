#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "file_utils.h"
#include "global.h"

/**
 * @brief
 * 
 * @param filepath 
 * @param working_dir 
 * @param output_filepath 
 */
char *get_filepath_in_working_dir(char *filepath, char *working_dir)
{
	char path_copy[1100];
	strcpy(path_copy, filepath);

	char *last_slash = strrchr(path_copy, '/');
	char *basename;
	if (last_slash == NULL)
	{
		basename = path_copy;
	}
	else
	{
		basename = last_slash + 1;
	}

	char *out_path = (char *)malloc((strlen(working_dir) + strlen(basename) + 2) * sizeof(char));
	sprintf(out_path, "%s/%s", working_dir, basename);

	return out_path;
}