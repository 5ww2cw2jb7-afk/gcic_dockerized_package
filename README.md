# GCIC Shiny App

**Gene-centered identification of cis-regulatory islands**

遺伝子を起点としたシス制御アイランドの同定・解析ツール

![publication](https://img.shields.io/badge/publication-2026-blue) ![platform](https://img.shields.io/badge/platform-Docker-2496ED) ![interface](https://img.shields.io/badge/interface-Shiny-276DC3) ![Python](https://img.shields.io/badge/Python-3.10.12-brightgreen) ![R](https://img.shields.io/badge/R-4.3.2-brightgreen) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25662104.svg)](https://doi.org/10.5281/zenodo.25662104)

Developed by **Ohmori Lab**

## Access / アクセス

- [Associated publication — BMC Genomics (2026)](https://doi.org/10.1186/s12864-026-12846-0)
- [Input data — Zenodo (FASTA/BED)](https://doi.org/10.5281/zenodo.18111654)
- [Installation and usage / インストール・使用方法](#installation--usage--インストール・使用方法)
- [Citation / 引用方法](CITATION.cff)
- [GitHub Release v1.0.0](https://github.com/5ww2cw2jb7-afk/gcic_dockerized_package/releases/tag/v1.0.0)
- [Software archive — Zenodo v1.0.0](https://doi.org/10.5281/zenodo.25662104)

## Overview / 概要

GCIC Shiny App provides an interactive R Shiny interface to a Python-based GCIC analysis pipeline. Docker provides a consistent execution environment across operating systems for reproducible research.

GCIC解析を行うためのR Shinyベースのアプリケーションです。Pythonによる解析パイプラインを備え、Dockerを用いてOS間で再現性のある実行環境を提供します。

## Associated Publication / 関連論文

**Gene-centered identification of cis-regulatory islands highlights regulatory landscapes complementary to motif-centric approaches**  
*BMC Genomics*, 2026.  
https://doi.org/10.1186/s12864-026-12846-0

## Installation & Usage / インストール・使用方法

### Prerequisites / 必要環境

- Docker Desktop (macOS / Windows), or Docker Engine (Linux) with Docker Compose.
- Start Docker before running the application.

### Input Data / 入力データ

Large FASTA/BED inputs are distributed separately via [Zenodo](https://doi.org/10.5281/zenodo.18111654). Download the required files into the repository root before starting the application.

Example filenames:

- `gene_regions.5prime.fa`
- `gene_regions.bed`
- `ATgene_regions.5prime.fa`
- `ATgene_regions.bed`

### Build and Run / 起動方法

From the repository root, run:

```bash
docker compose up --build -d
```

Open [http://localhost:3838/gcic/](http://localhost:3838/gcic/) in your browser after the container starts.

### Outputs / 出力

Results are saved in `./results/` on the host, using a directory mounted into the container.

## Recorded Environment / 記録された実行環境

| Component | Version |
| --- | --- |
| Docker | 29.1.3 |
| Docker Compose | v2.40.3-desktop.1 |
| Base image | `rocker/shiny:4.3.2` |
| R | 4.3.2 (2023-10-31) |
| Python | 3.10.12 |

Python dependency versions are pinned in `requirements.txt`.

## Reference Data / 参照データ

The application includes `motifs.txt`, a processed collection of motif information extracted and reorganized from publicly available PLACE entries. It is not the complete original PLACE database; the original database files are not redistributed here.

For the full resource, consult the [official PLACE database](https://rapdb.dna.naro.go.jp/PLACE/?action=newplace).

Please cite the original PLACE publication when using this application or its motif information:

Higo, K., Ugawa, Y., Iwamoto, M. and Korenaga, T. (1999). Plant cis-acting regulatory DNA elements (PLACE) database: 1999. *Nucleic Acids Research*, 27(1), 297–300.

## License / 利用条件

GCIC is available for non-commercial academic research and educational purposes under [LICENSE.txt](LICENSE.txt).
Commercial use requires prior written permission from the author.
Third-party materials remain subject to their respective terms.

GCICは非商用の学術研究および教育目的で利用できます。
商用利用には著者の事前の書面による許可が必要です。
第三者の資料にはそれぞれの利用条件が適用されます。

## Citation / 引用方法

If you use GCIC in your research, please cite the original publication,
the specific software version used, and the relevant data sources.

GCICを研究に使用した場合は、原著論文、使用したソフトウェアの
バージョン、および関連するデータ出典を引用してください。

### Original Publication / 原著論文

Ohmori, Y. (2026).
Gene-centered identification of cis-regulatory islands highlights
regulatory landscapes complementary to motif-centric approaches.
*BMC Genomics*, 27, 522.
https://doi.org/10.1186/s12864-026-12846-0

### Software / ソフトウェア

Ohmori, Y. (2026).
GCIC: Dockerized Shiny application for GCIC analysis
(Version v1.0.0) [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.25662104

### Input Data / 入力データ

Input FASTA and BED files for GCIC analysis.
https://doi.org/10.5281/zenodo.18111654

## Archived Versions / バージョン別アーカイブ

| Version | GitHub Release | Zenodo DOI |
|---|---|---|
| v1.0.0 | [GitHub](https://github.com/5ww2cw2jb7-afk/gcic_dockerized_package/releases/tag/v1.0.0) | [10.5281/zenodo.25662104](https://doi.org/10.5281/zenodo.25662104) |

For reproducibility, please cite the DOI of the specific version used.

研究の再現性を確保するため、使用したバージョン固有のDOIを
引用してください。
