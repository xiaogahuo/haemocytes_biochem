#!/bin/bash
# https://www.cnblogs.com/chenwenyan/p/11321272.html
# https://cloud.tencent.com/developer/article/1670338
# https://zenodo.org/records/10515792

exp_name=$1
subtype=$2


sumstats_file_name="/data/UKBioBank/LDScore_EUR/sumstats_ALL/Hae_Bio_MDD_Subtype_1VS2.txt"

# 构建路径
out_path="/data/UKBioBank/bed_Data/${exp_name}/${subtype}/LDGC_Subtype1VS2/"
# 判断路径是否存在，如果不存在则创建
if [ ! -d "${out_path}" ]; then
    echo "路径 ${out_path} 不存在，正在创建..."
    mkdir -p "${out_path}"
else
    echo "路径 ${out_path} 已存在。"
fi


while IFS= read -r line; do
    echo "${line}"
    /home/user/ldsc/ldsc.py \
        --rg "/data/UKBioBank/LDScore_EUR/sumstats_ALL/${line}.sumstats.gz","/data/UKBioBank/bed_Data/${exp_name}/${subtype}/LDGC_Subtype1VS2/${line}_common.sumstats.gz" \
        --ref-ld-chr "/data/UKBioBank/LDScore_EUR/LDscore/" \
        --w-ld-chr "/data/UKBioBank/LDScore_EUR/LDscore/" \
        --n-blocks 200 \
        --print-delete-vals \
        --out "${out_path}${line}"
done < "${sumstats_file_name}"