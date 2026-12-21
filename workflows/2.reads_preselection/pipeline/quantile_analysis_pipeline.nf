params.out_dir=''
params.bam_model1 = ''
params.bam_model3 = ''
params.bam_model8 = ''
params.dnascent_folder=''
params.mp_read_ids=''
params.step_x=''
params.quantile_threshold=''
params.num_points_thre=''

if (!params.mp_read_ids) {
    error "Set params.mp_read_ids to the MP-selected read-ID list."
}

bam_files=Channel.of(params.bam_model1,params.bam_model3,params.bam_model8).map{[it,it]}.view()
mp_read_ids = Channel.fromPath(params.mp_read_ids, checkIfExists: true)

process compute_quantile_profile_bam {
    publishDir path: params.out_dir, mode: 'copy'
    input:
    	tuple  val(parent), path(x) from bam_files
    output:
    	file "*.txt" into list_ids_bam
	file "reference_level*"
    script:
    """
    python3 ${projectDir}/src/compute_quantile.py \
    --in_bam $x \
    --in_bam_path $parent \
    --res_step $params.step_x \
    --quant_thre $params.quantile_threshold \
    --num_points $params.num_points_thre \
    --out_folder $params.out_dir \
    """
    }

process compute_quantile_profile_dnascent2 {
    publishDir path: params.out_dir, mode: 'copy'
    output:
    	file "*.txt" into list_ids_dnascent
	file "dnascent_filtered_rdna_raw*" into signals_dnascent_raw
	file "*reference_level*"
    script:
    """
    python3 ${projectDir}/src/compute_quantile_dnascent2.py \
    --in_folder $params.dnascent_folder \
    --res_step $params.step_x \
    --quant_thre $params.quantile_threshold \
    --num_points $params.num_points_thre \
    --out_folder $params.out_dir \
    """
    }

process union_read_ids {
    publishDir path: params.out_dir, mode: 'copy'
    input:
    	file files_read_ids_bam from list_ids_bam.collect()
    	file files_read_ids_dnascent from list_ids_dnascent
    output:
    	file "*.txt" into read_id_union
    script:
    """
    python3 ${projectDir}/src/union_of_readids.py \
    --read_id_bam $files_read_ids_bam \
    --read_id_dnascent $files_read_ids_dnascent \
    """
    }

process intersect_mp_read_ids {
    publishDir path: params.out_dir, mode: 'copy'
    input:
        file quantile_read_ids from read_id_union
        file mp_read_id_file from mp_read_ids
    output:
        file "listid_intersection.txt" into read_id_intersection
    script:
    """
    python3 ${projectDir}/src/intersect_readids.py \
    --read_id_union $quantile_read_ids \
    --read_id_mp $mp_read_id_file \
    --output listid_intersection.txt
    """
    }

process filter_bams {
    publishDir path: params.out_dir, mode: 'copy'
    input:
	file read_id_file from read_id_intersection
    output:
	file "*" into bam_extracted_ids    
    script:
    """
    samtools view -N $read_id_file $params.bam_model1 -b > mod_mappings_filtered_model1.bam
    samtools view -N $read_id_file $params.bam_model3 -b > mod_mappings_filtered_model3.bam
    samtools view -N $read_id_file $params.bam_model8 -b > mod_mappings_filtered_model8.bam
    """ }

process filter_dnascent {
    publishDir path: params.out_dir, mode: 'copy'
    input:
	file read_id_file from read_id_intersection
	file data_frame_dnascent from signals_dnascent_raw
    output:
	file "dnascent_filtered_readid_union.tsv.gz" into filtered_dnascent_data
    script:
    """
    python3 ${projectDir}/src/filter_dnascent_dataframe.py \
    --input_dataframe $data_frame_dnascent \
    --input_file_readid $read_id_file \
    """ }

process parsing_files {
    publishDir path: params.out_dir, mode: 'copy'
    input:
        file bam_to_parse from bam_extracted_ids.flatten()
    output:
        file "*_smdata.rds" into parsed_bam_data

    // Parser output is staged here for the final annotation process.
    script:
        """
        Rscript ${projectDir}/src/parsing_bam_function.r \
        -i $bam_to_parse \
        -p . \
        """.trim().replaceAll(" +", " ")
}

process prepare_annotation {
    publishDir path: "${params.out_dir}/annotation_chunks", mode: 'copy'
    cpus 30
    input:
        file parsed_bam_files from parsed_bam_data.collect()
        file dnascent_data from filtered_dnascent_data
    output:
        file "chunk_*.rds" into annotation_chunk_files
        file "stats.txt"
    script:
    """
    # All intersection-filtered inputs are staged in this task directory.
    Rscript ${projectDir}/src/prepare_annotation.R .

    mv annotation_chunks/chunk_*.rds .
    mv annotation_chunks/stats.txt .
    """
}
