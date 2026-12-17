# 输入与参考
UTF-8 JSON，结果标准输出，输入/资源错误标准错误并返回 2；无候选正常返回 0。仅允许下列字段。

| 字段 | 要求 |
|---|---|
| task / assembly | design 或 review；GRCh38/hg38 或 GRCh37/hg19，显式给出。 |
| target 或 chr/start/end | 内置变异名可用空格或短横线，或者选 chr1–chr22、chrX、chrY 的 1–400 bp 公共参考区间（闭区间、1 起算）。内置变异与同时给出的坐标必须相符；未知名称须给坐标，此时只按区域计算，不声称基因注释。 |
| mode / product_bp | pcr / short / sequencing；默认 pcr；short 为 80–120 bp，其它 130–220，可显式改为 60–450 内的闭区间。 |
| return_count / engine | 仅设计；默认 3 对（1–10）。auto：内置命名位点用离线目录，其他坐标走实时；catalog：筛内置窗口有限候选，不应视为穷举；primer3：对指定窗口重算，考察前 100 对。 |
| forward / reverse | 仅复核，填写原始两条 5′→3′ 结合序列；15–35 nt，A/C/G/T，不含接头。 |
| layout / read_bp | 仅测序、配套选填；SE-F / SE-R / PE，1–600 bp，PE 两端相同，长度包括引物。仅按模型模拟从产物端起读、剪去引物后的保留区。 |
| reference_allele / alt_allele / position | 可选，单碱基用正链字母；position 仅当 start=end。用户提供的 alt 不是实验结论，非内置位点的 alt 不等同数据库已证实。 |

## 内置窗口
| 名称 | GRCh38 | GRCh37 | 正链 | 公共坐标出处 |
|---|---|---|---|---|
| BRAF V600E | chr7:140753336 | chr7:140453136 | A>T | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/312293059/) |
| KRAS G12D | chr12:25245350 | chr12:25398284 | C>T | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/RCV004668724.1/) |
| TP53 R175H | chr17:7675088 | chr17:7578406 | C>T | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/RCV000204931.31/) |

各组装的 501 bp 窗口来自 UCSC 序列 API；脚本按组装、染色体、坐标、参考碱基、窗口大小与 DNA SHA-256 校验并在结果附来源 URL。API start 从 0 起算，end 不含；候选永远返回正链闭区间，1 起算。三基因为负链，勿把转录本替换直接写成正链。这里的 ClinVar 链接用于坐标，不作临床判读。

## 自选公共核基因组区间
从 UCSC 下载目标所在染色体的原始 .fa.gz：[hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/) 或 [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/)，不解压或重压缩。例如放为 `<reference-dir>/hg38/chr17.fa.gz` 或 `<reference-dir>/hg19/chr17.fa.gz`。脚本固定核验两个组装、每组装 24 条主核染色体的发布 MD5 和长度，来源为 UCSC [hg38 MD5](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/md5sum.txt) 和 [hg19 MD5](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/md5sum.txt) 及其 chrom.sizes。MD5 是发布方的文件完整性标记，不是签名；文件应从官方 HTTPS 获取。不要将整条染色体打入 Skill 包。变更文件名不会绕过校验。无自填哈希开关，不支持 chrM、替代 contig 或非人类序列。

实时设计预先在独立本地环境安装 references/requirements-live.txt 所列的 primer3-py==2.2.0；默认内置目录与复核都不需要它。两版自选区间均以官方 chr17 文件实际验证：

    python scripts/assay.py examples/reference-region.json --reference-dir <reference-dir>
    python scripts/assay.py examples/reference-region-grch37.json --reference-dir <reference-dir>

## 怎么读
设计会回贴 F 及 R 的反向互补、排除产物内未知碱基并保护目标左右各 10 bp。引物 Tm 的设计区间 57–63°C、同对差值≤2°C，GC 35–65%、长度 18–25 nt；盐和浓度是模型参数，不是实验配方。结构报告值为预测 Tm，不等同实际二聚体或发卡形成。输出 `target_in_retained_F/R` 指整个目标是否被该端剪后覆盖，不以双端拼接补齐。仅核对局部，不做全人基因组脱靶；必要时应另行本地特异性与群体变异筛查。绝不把候选当作实验结果。运行 `python -m unittest discover -s tests -v`；设置 AMPLICON_TEST_REFERENCE_DIR 指向上述官方参考目录启用额外集成测试。
