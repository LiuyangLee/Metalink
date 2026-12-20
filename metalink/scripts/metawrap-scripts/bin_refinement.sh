#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2018 Gherman Uritskiy
# SPDX-License-Identifier: MIT
# Based on MetaWRAP: https://github.com/bxlab/metaWRAP
# Metalink modifications (2026):
# - Added CheckM2-only and combined CheckM/CheckM2 quality workflows and reports.
# - Added unbinned/empty-bin filtering, single-bin-set handling, and robust cleanup.
# - Replaced global MetaWRAP configuration with local helper-script paths.
set -o pipefail

##############################################################################################################################################################
#
# This script is meant to be run on the outputs of binning.sh pipeline to analyze the metagenomic bins and arrive at the best possible putative genomes.
#
# Author of pipeline: German Uritskiy. I do not clain any authorship of the many programs this pipeline uses.
# For questions, bugs, and suggestions, contact me at guritsk1@jhu.edu.
#
##############################################################################################################################################################

##############################################################################################################################################################
#
# Metalink supports CheckM2-only refinement or the legacy combined CheckM/CheckM2 workflow.
# Final quality reports are reused to generate the genome information required by dRep.
#
# comm "Generating final CheckM QA table for binsO"
# checkm qa --tab_table binsO.checkm/lineage.ms binsO.checkm -f binsO.Chdb.tsv -t $threads -o 2
# cp work_files/binsO.Chdb.tsv metawrap_${comp}_${cont}_bins.Chdb.tsv
#
# Author of Metalink: liuyang Li
# For questions, bugs, and suggestions, contact me at cyanobacteria@yeah.net
#
##############################################################################################################################################################

help_message () {
	echo ""
	echo "Usage: metaWRAP bin_refinement [options] -o output_dir -A bin_folderA [-B bin_folderB -C bin_folderC]"
	echo "Note: the contig names in different bin folders must be consistant (must come from the same assembly)."
	echo ""
	echo "Options:"
	echo ""
	echo "	-o STR          output directory"
	echo "	-t INT          number of threads (default=1)"
	echo "	-m INT		memory available (default=40)"
	echo "	-c INT          minimum % completion of bins [should be >50%] (default=70)"
	echo "	-x INT          maximum % contamination of bins that is acceptable (default=10)"
	echo ""
	echo "	-A STR		folder with metagenomic bins (files must have .fa or .fasta extension)"
	echo "	-B STR		another folder with metagenomic bins"
	echo "	-C STR		another folder with metagenomic bins"
	echo ""
	echo "	--skip-refinement	dont use binning_refiner to come up with refined bins based on combinations of binner outputs"
	echo "	--skip-consolidation	choose the best version of each bin from all bin refinement iteration"
	echo "	--keep-ambiguous	for contigs that end up in more than one bin, keep them in all bins (default: keeps them only in the best bin)"
	echo "	--remove-ambiguous	for contigs that end up in more than one bin, remove them in all bins (default: keeps them only in the best bin)"
	echo "	--quick			adds --reduced_tree option to checkm, reducing runtime, especially with low memory"
	echo "	--quality-method STR	checkm2 or checkm_checkm2 (default: checkm2)"
	echo "	--checkm2-env STR	conda environment containing checkm2"
	echo "	--checkm2-db STR	path to the CheckM2 DIAMOND database"
	echo "";}

comm () { ${SOFT}/print_comment.py "$1" "-"; }
error () { ${SOFT}/print_comment.py "$1" "*"; exit 1; }
warning () { ${SOFT}/print_comment.py "$1" "*"; }
announcement () { ${SOFT}/print_comment.py "$1" "#"; }


# runs CheckM mini-pipeline on a single folder of bins
run_checkm () {
	if [[ -d ${1}.checkm ]]; then rm -r ${1}.checkm; fi
        comm "Running CheckM on $1 bins"
        checkm lineage_wf -x fa $1 ${1}.checkm -t $threads --pplacer_threads $p_threads
        if [[ ! -s ${1}.checkm/storage/bin_stats_ext.tsv ]]; then error "Something went wrong with running CheckM. Exiting..."; fi
        comm "Finalizing CheckM stats and plots..."
        ${SOFT}/summarize_checkm.py ${1}.checkm/storage/bin_stats_ext.tsv | (read -r; printf "%s\n" "$REPLY"; sort -rn -k2) > ${1}.stats
	if [[ $? -ne 0 ]]; then error "Cannot make checkm summary file. Exiting."; fi
}

run_checkm2 () {
	if [[ -d ${1}.checkm2 ]]; then rm -r ${1}.checkm2; fi
	comm "Running CheckM2 on $1 bins"
	conda run -n "$checkm2_env" checkm2 predict --input "$1" --output-directory "${1}.checkm2" \
		--threads "$checkm2_threads" --database_path "$checkm2_db" -x fa --force
	if [[ $? -ne 0 ]] || [[ ! -s ${1}.checkm2/quality_report.tsv ]]; then
		error "Something went wrong with running CheckM2. Exiting..."
	fi
	cp ${1}.checkm2/quality_report.tsv ${1}.quality_report.tsv
	if [[ $# -eq 1 ]]; then
		python ${SOFT}/summarize_checkm2.py ${1}.quality_report.tsv | (read -r; printf "%s\n" "$REPLY"; sort) > ${1}.stats
	else
		python ${SOFT}/summarize_checkm2.py ${1}.quality_report.tsv "$2" "$3" | (read -r; printf "%s\n" "$REPLY"; sort -rn -k2) > ${1}.stats
	fi
	if [[ $? -ne 0 ]]; then error "Cannot make CheckM2 summary file. Exiting."; fi
	rm -r ${1}.checkm2
}

run_checkm2_report () {
	if [[ -d ${1}.checkm2 ]]; then rm -r ${1}.checkm2; fi
	comm "Running CheckM2 on final $1 bins"
	conda run -n "$checkm2_env" checkm2 predict --input "$1" --output-directory "${1}.checkm2" \
		--threads "$checkm2_threads" --database_path "$checkm2_db" -x fa --force
	if [[ $? -ne 0 ]] || [[ ! -s ${1}.checkm2/quality_report.tsv ]]; then
		error "Something went wrong with running CheckM2. Exiting..."
	fi
	cp ${1}.checkm2/quality_report.tsv ${1}.quality_report.tsv
	rm -r ${1}.checkm2
}

# makes checkm plot on a folder of bins if run_checkm has already been run
plot_checkm () {
	comm "Making CheckM plot of $1 bins"
	checkm bin_qa_plot -x fa ${1}.checkm $1 ${1}.plot
	if [[ ! -s ${1}.plot/bin_qa_plot.png ]]; then warning "Something went wrong with making the CheckM plot. Exiting."; fi
	mv ${1}.plot/bin_qa_plot.png ${1}.png
	rm -r ${1}.plot
}


########################################################################################################
########################               LOADING IN THE PARAMETERS                ########################
########################################################################################################


# setting scripts and databases from config file (should be in same folder as main script)
SOFT=$(cd "$(dirname "$0")" && pwd)

# default params
threads=1; mem=40; out="false"; comp=70; cont=10; x=10; c=70;
bins1=None; bins2=None; bins3=None
bins1_label=""; bins2_label=""; bins3_label=""
# long options defaults
run_checkm=true; refine=true; cherry_pick=true; dereplicate=partial; quick=false
quality_method=checkm2; checkm2_env=metalink-checkm2-1.1.0-r2; checkm2_db=""; checkm2_threads=8

# load in params
OPTS=`getopt -o ht:m:o:x:c:A:B:C: --long help,skip-checkm,skip-refinement,skip-consolidation,keep-ambiguous,remove-ambiguous,quick,bins1-label:,bins2-label:,bins3-label:,quality-method:,checkm2-env:,checkm2-db:,checkm2-threads: -- "$@"`
# make sure the params are entered correctly
if [ $? -ne 0 ]; then help_message; exit 1; fi

# loop through input params
while true; do
        case "$1" in
                -t) threads=$2; shift 2;;
		-m) mem=$2; shift 2;;
                -o) out=$2; shift 2;;
		-x) cont=$2; shift 2;;
		-c) comp=$2; shift 2;;
		-A) bins1=$2; shift 2;;
		-B) bins2=$2; shift 2;;
		-C) bins3=$2; shift 2;;
                -h | --help) help_message; exit 0; shift 1;;
		--skip-checkm) run_checkm=false; shift 1;;
		--skip-refinement) refine=false; shift 1;;
		--skip-consolidation) cherry_pick=false; shift 1;;
		--keep-ambiguous) dereplicate=false; shift 1;;
		--remove-ambiguous) dereplicate=complete; shift 1;;
		--quick) quick=true; shift 1;;
			--bins1-label) bins1_label=$2; shift 2;;
				--bins2-label) bins2_label=$2; shift 2;;
				--bins3-label) bins3_label=$2; shift 2;;
				--quality-method) quality_method=$2; shift 2;;
			--checkm2-env) checkm2_env=$2; shift 2;;
			--checkm2-db) checkm2_db=$2; shift 2;;
			--checkm2-threads) checkm2_threads=$2; shift 2;;
                --) help_message; exit 1; shift; break ;;
                *) break;;
        esac
done

if [[ "$quality_method" != "checkm2" ]] && [[ "$quality_method" != "checkm_checkm2" ]]; then
	error "quality-method must be checkm2 or checkm_checkm2"
fi
if [[ -z "$checkm2_db" ]]; then
	error "checkm2-db is required"
fi
if [ "$run_checkm" == "false" ]; then
	error "--skip-checkm is incompatible with mandatory CheckM2 quality assessment"
fi

########################################################################################################
########################           MAKING SURE EVERYTHING IS SET UP             ########################
########################################################################################################

# check if all parameters are entered
if [[ $out == false ]] || [[  $bins1 == false ]] ; then
	comm "Non-optional parameters -o and/or -A were not entered"
	help_message; exit 1
fi

# Checks for correctly configures meta-scripts folder
if [ ! -s $SOFT/print_comment.py ]; then
	error "The folder $SOFT doesnt exist. Please make sure the helper scripts are in the same folder as $0"
fi

# determine --pplacer_threads count. It is either the max thread count or RAM/40, whichever is higher
ram_max=$((${mem%.*} / 40))
if (( $ram_max < $threads )); then
	p_threads=$ram_max
else
	p_threads=$threads
fi

comm "There is $mem RAM and $threads threads available, and each pplacer thread uses >40GB, so I will use $p_threads threads for pplacer"

########################################################################################################
########################               BEGIN REFINEMENT PIPELINE!               ########################
########################################################################################################
announcement "BEGIN PIPELINE!"
comm "setting up output folder and copying over bins..."
if [[ ! -d $out ]]; then
        mkdir $out
	if [[ ! -d $out ]]; then error "cannot make $out"; fi
else
        warning "Warning: $out already exists. Attempting to clean."
	rm -r ${out}/binsA
	rm -r ${out}/binsB
	rm -r ${out}/binsC
	rm -r ${out}/binsAB
	rm -r ${out}/binsBC
	rm -r ${out}/binsAC
	rm -r ${out}/binsABC
	rm ${out}/bin.*
fi


n_binnings=0
if [[ -d $bins1 ]]; then
	mkdir ${out}/binsA
	for F in ${bins1}/*; do
		BASE=${F##*/}
		### modified by metalink ###
		if [[ "$BASE" == *"unbinned"* ]]; then
			echo "Skipping $F because it is an unbinned file"
			continue
		fi
		### modified by metalink ###
		SIZE=$(stat -Lc%s "$F")
		if (( $SIZE > 1000)) && (( $SIZE < 50000000)); then
			cp $F ${out}/binsA/${BASE%.*}.fa
		else
			echo "Skipping $F because the bin size is not between 1kb and 50Mb"
		fi
	done
	n_binnings=$((n_binnings +1))
	comm "there are $(ls ${out}/binsA | wc -l) bins in binsA"
	if [[ $(ls ${out}/binsA | wc -l) -eq 0 ]]; then error "Please provide valid input. Exiting..."; fi
else
	error "$bins1 is not a valid directory. Exiting."
fi

if [[ -d $bins2 ]]; then
	mkdir ${out}/binsB
	for F in ${bins2}/*; do
		BASE=${F##*/}
		### modified by metalink ###
		if [[ "$BASE" == *"unbinned"* ]]; then
			echo "Skipping $F because it is an unbinned file"
			continue
		fi
		### modified by metalink ###
		SIZE=$(stat -Lc%s "$F")
		if (( $SIZE > 1000)) && (( $SIZE < 50000000)); then
			cp $F ${out}/binsB/${BASE%.*}.fa
		else
			echo "Skipping $F because the bin size is not between 1kb and 50Mb"
		fi
        done
	n_binnings=$((n_binnings +1))
	comm "there are $(ls ${out}/binsB | wc -l) bins in binsB"
	if [[ $(ls ${out}/binsB | wc -l) -eq 0 ]]; then error "Please provide valid input. Exiting..."; fi
fi

if [[ -d $bins3 ]]; then
	mkdir ${out}/binsC
	for F in ${bins3}/*; do
		BASE=${F##*/}
		### modified by metalink ###
		if [[ "$BASE" == *"unbinned"* ]]; then
			echo "Skipping $F because it is an unbinned file"
			continue
		fi
		### modified by metalink ###
		SIZE=$(stat -Lc%s "$F")
		if (( $SIZE > 1000)) && (( $SIZE < 50000000)); then
			cp $F ${out}/binsC/${BASE%.*}.fa
		else
			echo "Skipping $F because the bin size is not between 1kb and 50Mb"
		fi
        done
	n_binnings=$((n_binnings +1))
	comm "there are $(ls ${out}/binsC | wc -l) bins in binsC"
	if [[ $(ls ${out}/binsC | wc -l) -eq 0 ]]; then error "Please provide valid input. Exiting..."; fi
fi

comm "There are $n_binnings bin sets!"

if [[ ! -s ${out}/work_files/binsA.stats ]]; then
	comm "Fix contig naming by removing special characters..."
	for f in ${out}/binsA/*; do ${SOFT}/fix_config_naming.py $f > ${out}/tmp.fa; mv ${out}/tmp.fa $f; done
	for f in ${out}/binsB/*; do ${SOFT}/fix_config_naming.py $f > ${out}/tmp.fa; mv ${out}/tmp.fa $f; done
	if [[ -d $bins3 ]]; then
		for f in ${out}/binsC/*; do ${SOFT}/fix_config_naming.py $f > ${out}/tmp.fa; mv ${out}/tmp.fa $f; done
	fi
fi



# I have to switch directories here - Binning_refiner dumps everything into the current dir"
home=$(pwd)
cd $out

if [ "$refine" == "true" ] && [[ ! -s work_files/binsA.stats ]]; then
	announcement "BEGIN BIN REFINEMENT"
	if [[ $n_binnings -eq 1 ]]; then
		comm "There is only one bin folder, so no refinement of bins possible. Moving on..."
	elif [[ $n_binnings -eq 2 ]]; then
		comm "There are two bin folders, so we can consolidate them into a third, more refined bin set."
		${SOFT}/binning_refiner.py -1 binsA -2 binsB -o Refined_AB
		comm "there are $(ls Refined_AB/Refined | grep ".fa" | wc -l) refined bins in binsAB"
		mv Refined_AB/Refined binsAB
		if [[ $? -ne 0 ]]; then error "Bin_refiner did not finish correctly. Exiting..."; fi
		rm -r Refined_AB
	elif [[ $n_binnings -eq 3 ]]; then
		comm "There are three bin folders, so there 4 ways we can refine the bins (A+B, B+C, A+C, A+B+C). Will try all four in parallel!"

		${SOFT}/binning_refiner.py -1 binsA -2 binsB -3 binsC -o Refined_ABC &
		${SOFT}/binning_refiner.py -1 binsA -2 binsB -o Refined_AB &
		${SOFT}/binning_refiner.py -1 binsC -2 binsB -o Refined_BC &
		${SOFT}/binning_refiner.py -1 binsA -2 binsC -o Refined_AC &

		wait

		comm "there are $(ls Refined_AB/Refined | grep ".fa" | wc -l) refined bins in binsAB"
		comm "there are $(ls Refined_BC/Refined | grep ".fa" | wc -l) refined bins in binsBC"
		comm "there are $(ls Refined_AC/Refined | grep ".fa" | wc -l) refined bins in binsAC"
		comm "there are $(ls Refined_ABC/Refined | grep ".fa" | wc -l) refined bins in binsABC"


		mv Refined_ABC/Refined binsABC
		if [[ $? -ne 0 ]]; then error "Bin_refiner did not finish correctly with A+B+C. Exiting..."; fi
		rm -r Refined_ABC

		mv Refined_AB/Refined binsAB
		if [[ $? -ne 0 ]]; then error "Bin_refiner did not finish correctly with A+B. Exiting..."; fi
		rm -r Refined_AB

		mv Refined_BC/Refined binsBC
		if [[ $? -ne 0 ]]; then error "Bin_refiner did not finish correctly with B+C. Exiting..."; fi
		rm -r Refined_BC

		mv Refined_AC/Refined binsAC
		if [[ $? -ne 0 ]]; then error "Bin_refiner did not finish correctly with A+C. Exiting..."; fi
		rm -r Refined_AC
	else
		error "Something is off here - somehow there are not 1, 2, or 3 bin folders ($n_binnings)"
	fi
	comm "Bin refinement finished successfully!"
elif [ "$refine" == "true" ] && [[ -s work_files/binsM.stats ]]; then
	comm "Previous bin refinment files found. If this was not intended, please re-run with a clear output directory. Skipping refinement..."
else
	comm "Skipping bin refinement. Will proceed with the $n_binnings bins specified."
fi

comm "fixing bin naming to .fa convention for consistancy..."
for i in $(ls); do
	for j in $(ls $i | grep .fasta); do
		mv ${i}/${j} ${i}/${j%.*}.fa
	done
done

comm "making sure every refined bin set contains bins..."
for bin_set in $(ls | grep bins); do
	if [[ $(ls $bin_set|grep -c fa) == 0 ]]; then
		comm "Removing bin set $bin_set because it yielded 0 refined bins ... "
		rm -r $bin_set
	fi
done


########################################################################################################
########################              RUN CHECKM ON ALL BIN SETS                ########################
########################################################################################################
if [ "$run_checkm" == "true" ] && [[ ! -s work_files/binsM.stats ]]; then
	announcement "RUNNING CHECKM ON ALL SETS OF BINS"
	### modified by metalink ###
	# Remove empty .fa files and empty bin sets to prevent CheckM from failing
	for bin_set in $(ls | grep -v tmp | grep -v stats | grep bins); do
		if [ -d "$bin_set" ]; then
			find "$bin_set" -name "*.fa" -size 0 -delete
			if [ -z "$(ls -A $bin_set 2>/dev/null)" ]; then
				comm "Removing bin set $bin_set because it contains no valid bins after removing empty files"
				rm -r "$bin_set"
			fi
		fi
	done
	### modified by metalink ###
	for bin_set in $(ls | grep -v tmp | grep -v stats | grep bins); do
		if [ "$quality_method" == "checkm2" ]; then
				run_checkm2 $bin_set
			else
				comm "Running CheckM on $bin_set bins"
		if [[ -d ${bin_set}.checkm ]]; then rm -r ${bin_set}.checkm; fi
		if [[ ! -d ${bin_set}.tmp ]]; then mkdir ${bin_set}.tmp; fi
		if [ "$quick" == "true" ]; then
			comm "Note: running with --reduced_tree option"
			checkm lineage_wf -x fa $bin_set ${bin_set}.checkm -t $threads --tmpdir ${bin_set}.tmp --pplacer_threads $p_threads --reduced_tree
		else
			checkm lineage_wf -x fa $bin_set ${bin_set}.checkm -t $threads --tmpdir ${bin_set}.tmp --pplacer_threads $p_threads
		fi

		if [[ ! -s ${bin_set}.checkm/storage/bin_stats_ext.tsv ]]; then error "Something went wrong with running CheckM. Exiting..."; fi
		${SOFT}/summarize_checkm.py ${bin_set}.checkm/storage/bin_stats_ext.tsv $bin_set | (read -r; printf "%s\n" "$REPLY"; sort) > ${bin_set}.stats
		if [[ $? -ne 0 ]]; then error "Cannot make checkm summary file. Exiting."; fi
		rm -r ${bin_set}.checkm; rm -r ${bin_set}.tmp
			fi

		num=$(cat ${bin_set}.stats | awk -v c="$comp" -v x="$cont" '{if ($2>=c && $2<=100 && $3>=0 && $3<=x) print $1 }' | wc -l)
		comm "There are $num 'good' bins found in $bin_set! (>${comp}% completion and <${cont}% contamination)"
	done
elif [ "$run_checkm" == "true" ] && [[ -s work_files/binsM.stats ]]; then
	comm "Previous bin refinement files found. If this was not intended, please re-run with a clear output directory. Skipping CheckM runs..."
	rm -r bins*
	cp -r work_files/binsA* ./
	cp -r work_files/binsB* ./
	cp -r work_files/binsC* ./
else
	comm "Skipping CheckM. Warning: bin consolidation will not be possible."
fi

########################################################################################################
########################               CONSOLIDATE ALL BIN SETS                 ########################
########################################################################################################
if [ "$cherry_pick" == "true" ]; then
	announcement "CONSOLIDATING ALL BIN SETS BY CHOOSING THE BEST VERSION OF EACH BIN"
	if [[ $n_binnings -eq 1 ]]; then
	        comm "There is only one original bin folder, so no refinement of bins possible. Moving on..."
		cp -r binsA binsO
			cp binsA.stats binsO.stats
			best_bin_set=binsO
	elif [[ $n_binnings -eq 2 ]] || [[ $n_binnings -eq 3 ]]; then
		comm "There are $n_binnings original bin folders, plus the refined bins."
		rm -r binsM binsM.stats
		cp -r binsA binsM; cp binsA.stats binsM.stats
		for bins in $(ls | grep .stats | grep -v binsM); do
			comm "merging $bins and binsM"
			${SOFT}/consolidate_two_sets_of_bins.py binsM ${bins%.*} binsM.stats $bins binsM1 $comp $cont
			if [[ $? -ne 0 ]]; then error "Something went wrong with merging two sets of bins"; fi
			rm -r binsM binsM.stats
			mv binsM1 binsM; mv binsM1.stats binsM.stats
		done

		if [[ $dereplicate == false ]]; then
			comm "Skipping dereplication of contigs between bins..."
			mv binsM binsO
			mv binsM.stats binsO.stats
		elif [[ $dereplicate == partial ]]; then
			comm "Scanning to find duplicate contigs between bins and only keep them in the best bin..."
			${SOFT}/dereplicate_contigs_in_bins.py binsM.stats binsM binsO
		elif [[ $dereplicate == complete ]]; then
			comm "Scanning to find duplicate contigs between bins and deleting them in all bins..."
			${SOFT}/dereplicate_contigs_in_bins.py binsM.stats binsM binsO remove
		else
			error "there was an error in deciding how to dereplicate contigs"
		fi

		best_bin_set=binsO
	else
		error "Something went wrong with determining the number of bin folders... The number was ${n_binnings}. Exiting."
	fi

elif [ "$cherry_pick" == "false" ]; then
	comm "Skipping bin consolidation. Will try to pick the best binning folder without mixing bins from different sources."
	if [ $run_checkm = false ]; then
		comm "cannot decide on best bin set because CheckM was not run. Will assume its binsA (first bin set)"
		cp -r binsA binsO
			cp binsA.stats binsO.stats
			best_bin_set=binsO
	elif [ $run_checkm = true ]; then
		max=0
		best_bin_set=none
		for bin_set in $(ls | grep .stats); do
			num=$(cat $bin_set | awk -v c="$comp" -v x="$cont" '{if ($2>=c && $2<=100 && $3>=0 && $3<=x) print $1 }' | wc -l)
			comm "There are $num 'good' bins found in ${bin_set%.*}! (>${comp}% completion and <${cont}% contamination)"
			if [ "$num" -gt "$max" ]; then
				max=$num
				best_bin_set=${bin_set%.*}
			fi
		done
		if [[ ! -d $best_bin_set ]]; then error "Something went wrong with deciding on the best bin set. Exiting."; fi
		comm "looks like the best bin set is $best_bin_set"
	else
		error "something is wrong with the run_checkm option (${run_checkm})"
	fi
else
	error "something is wrong with the cherry_pick option (${cherry_pick})"
fi

comm "You will find the best non-reassembled versions of the bins in $best_bin_set"


########################################################################################################
########################               FINALIZING THE REFINED BINS              ########################
########################################################################################################
announcement "FINALIZING THE REFINED BINS"


if [ "$run_checkm" == "true" ] && [ $dereplicate != "false" ]; then
	if [[ -z "$(find binsO -maxdepth 1 -name '*.fa' -print -quit)" ]]; then
		comm "No bins remain after consolidation; writing an empty CheckM2 quality report."
		printf 'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n' > binsO.quality_report.tsv
	elif [ "$quality_method" == "checkm2" ]; then
		if [[ $n_binnings -eq 1 ]]; then
			run_checkm2 binsO
		else
			run_checkm2 binsO manual binsM.stats
		fi
	else
		comm "Re-running CheckM on binsO bins"
	mkdir binsO.tmp

	if [ "$quick" == "true" ]; then
		checkm lineage_wf -x fa binsO binsO.checkm -t $threads --tmpdir binsO.tmp --pplacer_threads $p_threads --reduced_tree
	else
		checkm lineage_wf -x fa binsO binsO.checkm -t $threads --tmpdir binsO.tmp --pplacer_threads $p_threads
	fi

	### modified by metalink ###
	comm "Generating final CheckM QA table for binsO"
	checkm qa --tab_table binsO.checkm/lineage.ms binsO.checkm -f binsO.Chdb.tsv -t $threads -o 2
	### modified by metalink ###

	if [[ ! -s binsO.checkm/storage/bin_stats_ext.tsv ]]; then error "Something went wrong with running CheckM. Exiting..."; fi
	rm -r binsO.tmp
	if [[ $n_binnings -eq 1 ]]; then
		${SOFT}/summarize_checkm.py binsO.checkm/storage/bin_stats_ext.tsv | (read -r; printf "%s\n" "$REPLY"; sort -rn -k2) > binsO.stats
	else
		${SOFT}/summarize_checkm.py binsO.checkm/storage/bin_stats_ext.tsv manual binsM.stats | (read -r; printf "%s\n" "$REPLY"; sort -rn -k2) > binsO.stats
	fi
	if [[ $? -ne 0 ]]; then error "Cannot make checkm summary file. Exiting."; fi
	rm -r binsO.checkm
	fi
	num=$(cat binsO.stats | awk -v c="$comp" -v x="$cont" '{if ($2>=c && $2<=100 && $3>=0 && $3<=x) print $1 }' | wc -l)
	comm "There are $num 'good' bins found in binsO.checkm! (>${comp}% completion and <${cont}% contamination)"

	comm "Removing bins that are inadequate quality..."
	for bin_name in $(cat binsO.stats | grep -v compl | awk -v c="$comp" -v x="$cont" '{if ($2<c || $2>100 || $3<0 || $3>x) print $1 }' | cut -f1); do
		echo "${bin_name} will be removed because it fell below the quality threshhold after de-replication of contigs..."
		rm binsO/${bin_name}.fa
	done
	head -n 1 binsO.stats > binsO.stats.tmp
	cat binsO.stats | awk -v c="$comp" -v x="$cont" '$2>=c && $2<=100 && $3>=0 && $3<=x' >> binsO.stats.tmp
	mv binsO.stats.tmp binsO.stats
	if [ "$quality_method" == "checkm2" ]; then
		awk 'NR == FNR {
			if (FNR > 1) keep[$1]
			next
		}
		FNR == 1 || ($1 in keep)' \
			binsO.stats binsO.quality_report.tsv \
			> binsO.quality_report.tsv.tmp
		mv binsO.quality_report.tsv.tmp binsO.quality_report.tsv
	fi
	if [ "$quality_method" == "checkm_checkm2" ] && [ -s binsO.Chdb.tsv ]; then
		awk 'NR == FNR {
			if (FNR > 1) keep[$1]
			next
		}
		FNR == 1 || ($1 in keep)' \
			binsO.stats binsO.Chdb.tsv \
			> binsO.Chdb.tsv.tmp
		mv binsO.Chdb.tsv.tmp binsO.Chdb.tsv
	fi
	n=$(cat binsO.stats | grep -v comp | wc -l)
	comm "Re-evaluating bin quality after contig de-replication is complete! There are still $n high quality bins."
	if [ "$quality_method" == "checkm_checkm2" ] && [[ -n "$(find binsO -maxdepth 1 -name '*.fa' -print -quit)" ]]; then
		run_checkm2_report binsO
	fi
fi

if [ "$run_checkm" == "true" ] && [ "$dereplicate" == "false" ]; then
	if [[ -n "$(find binsO -maxdepth 1 -name '*.fa' -print -quit)" ]]; then
		run_checkm2_report binsO
	else
		printf 'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n' > binsO.quality_report.tsv
	fi
fi

if [ "$run_checkm" == "true" ]; then
	comm "making completion and contamination ranking plots for all refinement iterations"
	${SOFT}/plot_binning_results.py $comp $cont $(ls | grep ".stats")
	mkdir figures
	mv binning_results.eps figures/intermediate_binning_results.eps
	mv binning_results.png figures/intermediate_binning_results.png
fi

########################################################################################################
########################               MOVING OVER TEMPORARY FILES              ########################
########################################################################################################
announcement "MOVING OVER TEMPORARY FILES"

if [ "${bins1:$((${#bins1}-1)):1}" = "/" ]; then bins1=${bins1%/*}; fi
if [ "${bins2:$((${#bins2}-1)):1}" = "/" ]; then bins2=${bins2%/*}; fi
if [ "${bins3:$((${#bins3}-1)):1}" = "/" ]; then bins3=${bins3%/*}; fi

if [[ -z "$bins1_label" ]]; then bins1_label=${bins1##*/}; fi
if [[ -z "$bins2_label" ]]; then bins2_label=${bins2##*/}; fi
if [[ -z "$bins3_label" ]]; then bins3_label=${bins3##*/}; fi

if [[ -s work_files/binsM.stats ]]; then
	rm -r work_files/bins*
	rm -r ${bins1_label}_bins* ${bins2_label}_bins* ${bins3_label}_bins*
fi

mkdir -p work_files
for f in binsA* binsB* binsC* binsM* binsO*; do
	if [[ -e $f ]]; then mv $f work_files/; fi
done


cp -r work_files/binsO metawrap_${comp}_${cont}_bins
cp work_files/binsO.stats metawrap_${comp}_${cont}_bins.stats

### modified with metalink ###
if [ "$quality_method" == "checkm_checkm2" ]; then
	cp work_files/binsO.Chdb.tsv metawrap_${comp}_${cont}_bins.Chdb.tsv
fi
cp work_files/binsO.quality_report.tsv metawrap_${comp}_${cont}_bins.quality_report.tsv
### modified with metalink ###

cp -r work_files/binsA ${bins1_label}_bins
cp work_files/binsA.stats ${bins1_label}_bins.stats

if [[ $n_binnings -ge 2 ]]; then
	cp -r work_files/binsB ${bins2_label}_bins
	cp work_files/binsB.stats ${bins2_label}_bins.stats
fi

if [[ $n_binnings -eq 3 ]]; then
	cp -r work_files/binsC ${bins3_label}_bins
	cp work_files/binsC.stats ${bins3_label}_bins.stats
fi


if [ "$run_checkm" == "true" ]; then
        comm "making completion and contamination ranking plots of final outputs"
        ${SOFT}/plot_binning_results.py $comp $cont $(ls | grep ".stats")
	mv binning_results.eps figures/binning_results.eps
	mv binning_results.png figures/binning_results.png

	comm "making contig membership files (for Anvio and other applications)"
	for dir in *_bins; do
		echo "summarizing $dir ..."
		for i in ${dir}/*.fa; do f=${i##*/}; for c in $(cat $i | grep ">"); do echo -e "${c##*>}\t${f%.*}"; done; done > ${dir}.contigs
	done
fi

cd $home

########################################################################################################
########################     BIN_REFINEMENT PIPELINE SUCCESSFULLY FINISHED!!!   ########################
########################################################################################################
announcement "BIN_REFINEMENT PIPELINE FINISHED SUCCESSFULLY!"
