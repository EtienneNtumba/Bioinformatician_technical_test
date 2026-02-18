#!/bin/bash -ue
# Count heterozygous sites passing QC filters.
# bcftools query works on both plain and bgzipped VCFs.
export HET_COUNT=$(bcftools query -f '[%GT]\t[%DP]\t[%GQ]\n' TXBZa1Rf.gvcf.gz         | awk -F'\t' '
        BEGIN { count = 0 }
        {
            gt = $1; dp = $2 + 0; gq = $3 + 0
            if ((gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0")                     && dp > 20 && gq >= 30) {
                count++
            }
        }
        END { print count }
    ')

# capture process environment
set +u
set +e
cd "$NXF_TASK_WORKDIR"

nxf_eval_cmd() {
    {
        IFS=$'\n' read -r -d '' "${1}";
        IFS=$'\n' read -r -d '' "${2}";
        (IFS=$'\n' read -r -d '' _ERRNO_; return ${_ERRNO_});
    } < <((printf '\0%s\0%d\0' "$(((({ shift 2; "${@}"; echo "${?}" 1>&3-; } | tr -d '\0' 1>&4-) 4>&2- 2>&1- | tr -d '\0' 1>&4-) 3>&1- | exit "$(cat)") 4>&1-)" "${?}" 1>&2) 2>&1)
}

echo '' > .command.env
#
echo HET_COUNT="${HET_COUNT[@]}" >> .command.env
echo /HET_COUNT/ >> .command.env
