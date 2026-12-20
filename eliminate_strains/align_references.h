#ifndef ALIGN_REFERENCE_H
#define ALIGN_REFERENCE_H

#include "global.h"

/**
 * @brief 
 * 
 * @param non_imputed_positions_filepath 
 * @param sam_results_str 
 * @return ReferencesData 
 */
ReferencesData align_references(char *non_imputed_positions_filepath, SAMResults sam_results_str);

#endif // ALIGN_REFERENCE_H
