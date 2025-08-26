# TODO:
# - LOH after edit site: unexpected hom SNVs/SVs until end of chromosome - happens in 5% of cells
# - do off-target sites really matter?  better to scan all reads for integration? (duo's method)
# - check methylation between two WT sequencing runs
#   - in female cell lines sometimes see inactive X become active == large methylation change
# - need to verify that we can call inversions? translocations?
# - 

set -euxo pipefail
# base director of pipeline output to use, containing `inputs.json` and `outputs.json` maps
QC_OUTDIR=${1:-"/hpc/projects/data.science/yttria.aniseia/ipsc-wgs-qc/share/june-revio/_LAST/"}
# output directory
OUT="${4:-.}"

# sample number to treat as wild type
WT_NUM=${2:-"0"}

WFINPUTS="${QC_OUTDIR}/inputs.json"
WFOUTPUTS="${QC_OUTDIR}/outputs.json"

# TODO: loop over all samples from `jq '."humanwgs_family.family".samples' inputs.json`
SAMPLE_NUM=${2:-"0"}

SAMPLE_NAME=$(jq -r '."humanwgs_family.family".samples['"${SAMPLE_NUM}"'].sample_id' "${WFINPUTS}")
PARENT_ID=$(jq '[."humanwgs_family.family".samples['"${SAMPLE_NUM}"']|.father_id,.mother_id]|select(.!=null)[0]' "${WFINPUTS}")
PARENT_NUM=
# HACK: this should be obtained from inputs.json as well.
CCS_STATS=${3:-"/hpc/instruments/seq.84251R1/raw_data/r84251R1_20250509_225316/1_A01/statistics/m84251R1_250509_230053_s1.ccs_report.json"}


# create resource directory
PLOTDIR="resource/plots/"
mkdir -p "${OUT}/${PLOTDIR}"

## MARK: READ QC TEMPLATE
TEMPLATE_FILE="templates/read-qc-template.html"
OUTFILE="${SAMPLE_NAME// /_}-read-qc.html"

cp "${TEMPLATE_FILE}" "${OUTFILE}"

# workflow stats
# these come from ${WFOUTPUTS} humanwgs_family.stat* fields primarily.
# we also set highlight colors based on threshold valued
hifireads=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.stat_num_reads"['${SAMPLE_NUM}']')
readlen=$(cat "$WFOUTPUTS" | jq  -r '."humanwgs_family.stat_read_length_median"['${SAMPLE_NUM}']')
readq=$(cat "$WFOUTPUTS" | jq  -r '."humanwgs_family.stat_read_quality_median"['${SAMPLE_NUM}']')
mapreads=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.stat_mapped_read_count"['${SAMPLE_NUM}']')
mappct=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.stat_mapped_percent"['${SAMPLE_NUM}']')
depth=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.stat_mean_depth"['${SAMPLE_NUM}']')
readlenhl=$(if [ $(bc <<<"$readlen > 15000") -eq 1 ]; then echo "val-good"; elif [ $(bc <<<"$readlen > 12000") -eq 1 ]; then echo "val-caution"; else echo "val-bad"; fi)
readqhl=$(if [ $(bc <<<"$readq > 29") -eq 1 ]; then echo "val-good"; elif [ $(bc <<<"$readq > 22") -eq 1 ]; then echo "val-caution"; else echo "val-bad"; fi)
mapreadshl=$(if [ $(bc <<<"$mapreads > 4800000") -eq 1 ]; then echo "val-good"; elif [ $(bc <<<"$mapreads > 4200000") -eq 1 ]; then echo "val-caution"; else echo "val-bad"; fi)
mappcthl=$(if [ $(bc <<<"$mappct > 0.99") -eq 1 ]; then echo "val-good"; elif [ $(bc <<<"$mappct > 0.95") -eq 1 ]; then echo "val-caution"; else echo "val-bad"; fi)
depthhl=$(if [ $(bc <<<"$depth > 30") -eq 1 ]; then echo "val-good"; elif [ $(bc <<<"$depth > 20") -eq 1 ]; then echo "val-caution"; else echo "val-bad"; fi)

# read qc plots
# these are copied from paths listed in ${WFOUTPUTS} humanwgs_family.read_*_plot fields.
readlen_plot="${PLOTDIR}/${SAMPLE_NAME// /_}-read-length-histogram.png"
readq_plot="${PLOTDIR}/${SAMPLE_NAME// /_}-read-quality-histogram.png"
wf_readlen_plot=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.read_length_plot"['${SAMPLE_NUM}']')
cp "${wf_readlen_plot}" "${OUT}/${readlen_plot}"
wf_readq_plot=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.read_quality_plot"['${SAMPLE_NUM}']')
cp "${wf_readq_plot}" "${OUT}/${readq_plot}"

# CCS stats
#  from ${CCS_STATS}
reads=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Reads"')
readshl=$(if [ $reads -gt 6000000 ]; then echo "val-good"; elif [ $reads -gt 5000000 ]; then echo "val-caution"; else echo "val-bad"; fi)
q30reads=$(cat "$CCS_STATS" | jq '.attributes|from_entries|.">=Q30 Reads"')
q30readshl=$(if [ $q30reads -gt $((reads / 2)) ]; then echo "val-good"; else echo "val-caution"; fi)
quality=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Read Quality (median)"')
qualityhl=$(if [ $quality -gt 29 ]; then echo "val-good"; elif [ $quality -gt 22 ]; then echo "val-caution"; else echo "val-bad"; fi)
length=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Read Length (median, bp)"')
lengthhl=$(if [ $length -gt 15000 ]; then echo "val-good"; else echo "val-bad"; fi)
passes=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Number of Passes (mean)"')
passeshl=$(if [ $passes -gt 6 ]; then echo "val-good"; else echo "val-caution"; fi)

# Depth plots
# TODO: positional depth plots
depth_plot="${PLOTDIR}/${SAMPLE_NAME// /_}-depth-plot.png"
wf_depth_plot=$(cat "$WFOUTPUTS" | jq -r '."humanwgs_family.mosdepth_depth_distribution_plot"['${SAMPLE_NUM}']')
cp "${wf_depth_plot}" "${OUT}/${depth_plot}"
coverage_plots="<img src=\"${depth_plot}\" alt=\"Positional Depth\"/>"

# m4 substitution map for HTML template
subst=("-DSAMPLENAME=${SAMPLE_NAME}"
	   "-DHIFIREADS=${hifireads}"
	   "-DREADLEN=${readlen}"
	   "-DREADLENHL=${readlenhl}"
	   "-DREADQ=${readq}"
	   "-DREADQHL=${readqhl}"
	   "-DMAPREADS=${mapreads}"
	   "-DMAPREADSHL=${mapreadshl}"
	   "-DMAPPCT=${mappct}"
	   "-DMAPPCTHL=${mappcthl}"
	   "-DDEPTH=${depth}"
	   "-DDEPTHHL=${depthhl}"

	   "-DREADLENPLOT_PNG=${readlen_plot}"
	   "-DREADQPLOT_PNG=${readq_plot}"

	   "-DZMWINPUT=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMWs input"')"
	   "-DZMWPASS=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMWs pass filters"')"
	   "-DZMWFAIL=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMWs fail filters"')"

	   "-DZMWSHORTCUT=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMWs shortcut filters"')"
	   "-DCCSLENGTHFILTER=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMWs shortcut filters"')"
	   "-DCCSPASSESFILTER=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."Lacking full passes"')"
	   "-DCCSPOLISHINGFILTER=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."Reads failed polishing"')"
	   "-DCCSFULLLENGTHSUBREADS=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMW with full-length subread"')"
	   "-DCCSCONTROLFAIL=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."ZMW with control failure"')"

	   "-DCCSHIFIREADS=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Reads"')"
	   "-DCCSQ30READS=$(cat "$CCS_STATS" | jq '.attributes|from_entries|.">=Q30 Reads"')"
	   "-DCCSHIFIYIELD=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Yield (bp)"')"
	   "-DCCSHIFILEN=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Read Length (median, bp)"')"
	   "-DCCSHIFIREADQ=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Read Quality (median)"')"
	   "-DCCSHIFIPASSES=$(cat "$CCS_STATS" | jq '.attributes|from_entries|."HiFi Number of Passes (mean)"')"

	   "-DCCSHIFIREADSHL=${readshl}"
	   "-DCCSQ30READSHL=${q30readshl}"
	   "-DCCSHIFILENHL=${lengthhl}"
	   "-DCCSHIFIREADQHL=${qualityhl}"
	   "-DCCSHIFIPASSESHL=${passeshl}"

	   "-DCOVERAGEPLOTS=${coverage_plots}"
)
cat "${OUTFILE}" | m4 "${subst[@]}" > "${OUTFILE}"	



##MARK: EDIT VALIDATION

##MARK: VARIANT REPORT
snvfile=$(cat "$WFOUTPUTS" | jq -r '.".humanwgs_family.small_variant_tsv_annotated_filtered"['${SAMPLE_NUM}']')

# 5282298
# 5094329 
# MODERATE: 13501
# HIGH: 582

# 5094329
# 237323 bc2092
# MODERATE: 444
# HIGH: 15

#CHROM   POS     REF     ALT     FORMAT  sample  Allele  Consequence     IMPACT  SYMBOL  Gene    Feature_type
#chr     POS     REF     ALT     FORMAT  sample1 sample2 sample3         allele? consequence     impact     symbol
#chr1    10000458        T       C       GT:DP:AD:GQ:PL:RNC      1/1:16:0,16:53:60,54,0:..       ./.:.:.:.:.:.   1/1:20:0,20:56:59,58,0:..       C       intron_variant  MODIFIER        RBP7

                        # <tr>
                        #     <td>chr1</td>
                        #     <td>163152695</td>
                        #     <td >C>T</td>
                        #     <td >1/1</td>
                        #     <td>2</td>
                        #     <td>frameshift_variant</td>
                        #     <td>RGS5</td>
                        #     <td>S/X</td>
                        #     <td>rs770237874</td>
                        # </tr>
smallvar_row() {
	local chrom=$1
	local pos=$2
	local obs_alt=$3
	local gt=$4
	local dp=$5
	local csq=$6
	local gene=$7
	local amino=$8
	local known_var=$9

	local INDENT="                        "
	echo "${INDENT}<tr>"
	echo "${INDENT}    <td>${chrom}</td>"
	echo "${INDENT}    <td>${pos}</td>"
	echo "${INDENT}    <td>${obs_alt}</td>"
	echo "${INDENT}    <td>${gt}</td>"
	echo "${INDENT}    <td>${dp}</td>"
	echo "${INDENT}    <td>${csq}</td>"
	echo "${INDENT}    <td>${gene}</td>"
	echo "${INDENT}    <td>${amino}</td>"
	if [ -n "${known_var}" ]; then
		echo "${INDENT}    <td>${known_var}</td>"
	else
		echo "${INDENT}    <td>--</td>"
	fi
	echo "${INDENT}</tr>"
}


## SV

# this should be done in pipeline pre-annotation, probably. also small vars.

# merge
bcftools merge -m none "${A}" "${B}" "${C}" | bgzip > merge.vcf.gz
tabix merge.vcf.gz
# may need to remove long INFO fields INNER_REF, INNER_TIG, QRY_REGION for PAV?

# refine merge identities
truvari collapse -i merge.vcf.gz -o truvari_merge.vcf -c truvari_collapsed.vcf
# split
bcftools +split -i "GT!='./.'" -Oz -o truvari_merge_split truvari_merge.vcf
# euler intersection
truvari consistency -d -o truvari_consistency.tsv truvari_merge_split/a.vcf.gz truvari_merge_split/b.vcf.gz truvari_merge_split/c.vcf.gz


# samples will look for any variants in the list with (FLAG & (1 << SAMPLE_ID)) && ~(FLAG & (1 << PARENT_ID))
