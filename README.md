# Python 기반 GEO 전사체 2차 분석 파이프라인

**주 연구:** GSE159984 — 제2형 당뇨병 및 대사 스트레스 조건에서의 인간 췌도 전사체 분석
**범용성 검증:** GSE215421 — IVF vs NIFT 비교

설치 후 데이터셋별 JSON 설정 파일을 지정하면 다운로드부터 결과 시각화까지 7단계를 자동 실행합니다. Windows 검증 환경에서 두 데이터셋의 전체 분석을 확인하였습니다. 선택적 조건 비교 분석 모듈을 추가한 개발 환경에서는 전체 252개 자동화 테스트를 통과하였습니다.

## 1. 프로젝트 개요 (Project Overview)

본 프로젝트는 NCBI Gene Expression Omnibus(GEO)에 공개된 GSE159984 데이터를 활용하여 제2형 당뇨병(Type 2 Diabetes Mellitus, T2D)과 대사 스트레스 조건에서 나타나는 인간 췌도(Human Pancreatic Islets)의 유전자 발현 변화를 분석합니다.

주요 목적은 T2D 환자의 췌도에서 나타나는 차등 발현 유전자(Differentially Expressed Genes, DEGs)를 확인하고, 이를 포도당(Glucose) 및 팔미테이트(Palmitate)에 의한 대사 스트레스 조건과 비교하는 것입니다.

Python을 기반으로 데이터 다운로드, 품질 검사, 데이터 표준화, 차등 발현 유전자 선별, 기능적 풍부도 분석 및 시각화 과정을 자동화하였습니다.

본 프로젝트는 원시 RNA-seq 데이터로부터 새로운 차등 발현 분석을 수행하는 것이 아니라, GEO에 공개된 기존 차등 발현 분석 결과를 활용하는 2차 분석(Secondary Analysis) 프로젝트입니다.

추가로 서로 다른 연구의 공개 DEG 테이블에도 동일한 파이프라인을 적용할 수 있도록 CSV/TSV 및 gzip 압축 형식, 사용자 정의 열 매핑, 통계량 결측 행 보존, 중복 유전자 기호 처리 기능을 구현하였습니다.

## 2. 연구 질문 (Research Questions)

본 프로젝트에서는 다음 질문을 중심으로 분석을 수행합니다.

1. 제2형 당뇨병 환자의 인간 췌도에서 어떤 유전자들이 차등 발현되는가?
2. T2D 관련 유전자 발현 변화는 어떤 생물학적 과정 및 경로(Biological Pathways)와 연관되어 있는가?
3. T2D 관련 유전자 발현 변화는 포도당과 팔미테이트의 복합 대사 스트레스 조건에서도 관찰되는가?
4. 포도당 단독, 팔미테이트 단독 및 복합 처리 조건 사이에는 어떤 유전자 발현 차이가 나타나는가?
5. 각 조건에서 상향 및 하향 조절된 유전자들은 어떤 생물학적 기능과 연관되어 있는가?

## 3. 공개 데이터 출처 (Public Data Source)

### 3.1 데이터셋 정보

- 데이터베이스: NCBI Gene Expression Omnibus (GEO)
- 데이터셋: GSE159984
- 생물종: Homo sapiens
- 분석 조직: Human Pancreatic Islets
- 원본 데이터: [GSE159984 - NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159984)

### 3.2 분석 입력 파일

| 파일명 | 비교 조건 |
|---|---|
| `GSE159984_de-t2d.tsv.gz` | T2D vs. Control |
| `GSE159984_de-d4pg.tsv.gz` | Glucose + Palmitate |
| `GSE159984_de-d4p.tsv.gz` | Palmitate |
| `GSE159984_de-d4g.tsv.gz` | Glucose |

### 3.3 데이터 활용 범위

본 프로젝트는 원시 RNA-seq 데이터(FASTQ 또는 Raw Count)를 이용하여 차등 발현 분석을 새롭게 수행하는 프로젝트가 아닙니다.

GEO에 공개된 기존 차등 발현 분석 결과 테이블을 활용하여 다음과 같은 2차 분석을 수행합니다.

- 입력 데이터 품질 검사
- 데이터 구조 및 필수 컬럼 검증
- 데이터 표준화
- 차등 발현 유전자 선별
- 유전자 주석 결측 확인
- 기능적 풍부도 분석
- 분석 결과 시각화
- 조건 간 유전자 발현 변화 비교

### 3.4 범용성 검증 데이터셋

- 데이터셋: [GSE215421 - NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215421)
- 생물종: Homo sapiens
- 비교 조건: IVF vs NIFT (공개 비교 파일 1개를 검증에 사용)
- 입력 파일: `GSE215421_DESeq2_IVF_v_NIFT_results-genelist.csv.gz`
- 원본 구조: 61,960행, 155열, CSV.GZ
- `gene`은 Ensembl ID, `symbol`은 유전자 기호에 대응합니다.

## 4. 분석 파이프라인 (Analysis Workflow)

본 프로젝트는 다음과 같은 단계로 구성됩니다.

1. **데이터 다운로드 (Data Acquisition)**
   - NCBI GEO 공개 분석 파일 다운로드
   - 다운로드 파일 및 manifest 관리

2. **데이터 검증 (Data Validation)**
   - 입력 파일 무결성 검사
   - 필수 컬럼 및 데이터 구조 확인
   - 결측값 및 잘못된 데이터 형식 검사

3. **데이터 표준화 (Data Standardization)**
   - 데이터 컬럼명 표준화
   - 유전자 식별자 및 주석 정보 정리
   - 후속 분석을 위한 일관된 데이터 형식 생성

4. **차등 발현 분석 (Differential Expression Analysis)**
   - 통계적 기준에 따른 DEG 선별
   - 상향 및 하향 조절 유전자 분류
   - 조건별 분석 결과 저장

5. **DEG 시각화 (DEG Visualization)**
   - DEG 개수 비교 및 Volcano plot 생성
6. **기능적 풍부도 분석 (Functional Enrichment Analysis)**
   - GO 및 KEGG 분석, 전체/상향/하향 DEG 그룹별 분석
7. **풍부도 분석 시각화 (Enrichment Visualization)**
   - Dot plot, 비교 및 요약 그래프 생성

자동화 테스트는 위 7단계와 별도로 `python -m pytest -v`로 실행합니다.

## 5. 차등 발현 유전자 분석 (Differential Expression Analysis)

### 5.1 DEG 선별 기준

차등 발현 유전자는 다음 두 가지 기준을 모두 충족하는 경우 선별합니다.

| 분석 지표 | 선별 기준 |
|---|---|
| Adjusted p-value (`padj`) | &lt; 0.05 |
| Absolute log2 Fold Change (`\|log2FC\|`) | > 0.58 |

두 기준을 모두 만족하는 유전자를 유의한 차등 발현 유전자로 분류합니다.

분석 기준은 `config/datasets/GSE159984.json`에서 설정할 수 있도록 구성하였습니다.

### 5.2 조건별 DEG 분석 결과

표준화된 데이터에 DEG 선별 기준을 적용한 결과는 다음과 같습니다.

| 분석 조건 | 전체 유전자 수 | 유의한 DEG | 상향 조절 | 하향 조절 |
|---|---:|---:|---:|---:|
| T2D | 17,464 | 247 | 182 | 65 |
| Combined Stress | 18,197 | 1,253 | 577 | 676 |
| Palmitate | 17,884 | 560 | 172 | 388 |
| Glucose | 21,441 | 102 | 70 | 32 |

복합 대사 스트레스(Glucose + Palmitate) 조건에서 가장 많은 차등 발현 유전자가 확인되었습니다.

이는 복합 스트레스 조건에서 광범위한 유전자 발현 변화가 나타났음을 보여줍니다.

다만 DEG 수가 많다는 사실만으로 포도당과 팔미테이트 사이의 상승적 상호작용(Synergistic Interaction)이 입증되는 것은 아닙니다.

원본의 유효 통계량을 가진 행 전체를 대상으로 한 `deg_summary.csv` 결과는 다음과 같습니다. 위 표는 주석이 있는 표준화 데이터 기준이며, 아래 표는 주석 결측 DEG까지 포함한 기준입니다.

| 조건 | 전체 행 | 전체 DEG | 상향 | 하향 | 주석 있는 DEG | 주석 없는 DEG |
|---|---:|---:|---:|---:|---:|---:|
| T2D | 17,499 | 247 | 182 | 65 | 247 | 0 |
| Combined Stress | 18,235 | 1,254 | 577 | 677 | 1,253 | 1 |
| Palmitate | 17,918 | 560 | 172 | 388 | 560 | 0 |
| Glucose | 21,485 | 104 | 72 | 32 | 102 | 2 |

### 5.3 유전자 주석 결측 처리 (Missing Gene Annotation)

원본 데이터의 일부 행에서는 Gene Symbol과 Ensembl ID가 누락되어 있음을 확인하였습니다.

별도의 결측 주석 검사를 통해 다음과 같은 결과를 확인하였습니다.

| 분석 조건 | 주석 결측 행 | 결측 행 중 유의한 DEG |
|---|---:|---:|
| T2D | 35 | 0 |
| Combined Stress | 38 | 1 |
| Palmitate | 34 | 0 |
| Glucose | 44 | 2 |

유전자 식별이 불가능한 행은 표준화된 유전자 기호 기반 분석에서 제외하였습니다.

따라서 원본 데이터 기반 DEG 수와 주석이 있는 표준화 데이터 기반 DEG 수 사이에는 차이가 발생할 수 있습니다. 원본 전체 DEG는 평면 CSV(`deg/<조건>_all_deg.csv` 등), 주석 있는 DEG는 하위 폴더(`deg/<조건>/all_deg.csv` 등), 주석 없는 유의 DEG는 `deg/unannotated/`에 저장합니다.

### 5.4 신규 데이터 검증 결과 (GSE215421)

| 검증 항목 | 독립 pandas 계산 | 파이프라인 결과 |
|---|---:|---:|
| 원본 행 | 61,960 | 61,960 |
| 유효 통계량 행 | 56,909 | 56,909 |
| 제외 행 | 5,051 | 5,051 |
| 전체 DEG | 6 | 6 |
| 상향 조절 | 0 | 0 |
| 하향 조절 | 6 | 6 |

유효 통계량 행의 중복 유전자 기호 수(첫 등장 이후 중복 행 기준)는 4,319개입니다. 원본 Ensembl ID는 모두 고유하며, 서로 다른 ID를 가진 행은 유지합니다. 제외된 5,051개 행이 별도 CSV에 저장되었음을 실제 파일을 읽어 확인하였습니다. 위 비교는 DEG 개수에 대한 독립 검증이며 모든 통계 계산의 독립 재현을 의미하지는 않습니다.

## 6. 기능적 풍부도 분석 (Functional Enrichment Analysis)

### 6.1 분석 목적

차등 발현 유전자 목록을 활용하여 특정 생물학적 과정이나 기능에 속하는 유전자가 통계적으로 유의하게 많이 포함되어 있는지 확인합니다.

이를 통해 각 대사 스트레스 조건에서 나타나는 유전자 발현 변화의 생물학적 의미를 탐색합니다.

### 6.2 Gene Set Libraries

본 프로젝트에서는 Enrichr에서 제공하는 네 가지 유전자 집합 데이터베이스를 사용합니다.

| 분석 라이브러리 | 버전 | 유전자 집합 수 |
|---|---|---:|
| GO Biological Process | 2023 | 5,406 |
| GO Molecular Function | 2023 | 1,147 |
| GO Cellular Component | 2023 | 472 |
| KEGG Human | 2021 | 320 |

데이터 다운로드 및 관리는 GSEApy 1.3.2를 활용하였습니다.

유전자 집합 데이터와 메타데이터는 `data/gene_sets/`에 저장합니다.

각 메타데이터에는 다음 정보가 포함됩니다.

- 라이브러리 이름
- 데이터 출처
- 생물종
- 다운로드 시간
- GSEApy 버전
- 유전자 집합 수
- SHA-256 체크섬

### 6.3 분석 설정

- FDR 기준: 0.05
- 생물종: Homo sapiens
- 분석 유전자 그룹:
  - All DEGs
  - Upregulated DEGs
  - Downregulated DEGs

GSE159984는 4개 비교 조건 × 3개 유전자 그룹 × 4개 라이브러리로 총 48개 조합을, GSE215421은 1개 비교 조건 × 3개 그룹 × 4개 라이브러리로 총 12개 조합을 처리합니다.

각 라이브러리와 유효한 배경 유전자 기호의 교집합을 배경으로 사용하고, DEG 기호를 이 배경에 매핑한 뒤 초기하분포 기반 과대표현 분석(ORA)을 수행합니다. 각 그룹·라이브러리의 검정에 Benjamini–Hochberg 보정을 적용합니다. 유전자 기호는 집합으로 중복 제거하므로 여러 Ensembl ID가 같은 기호를 가질 때 경로 분석에서 하나로 합쳐질 수 있습니다.

### 6.4 기능적 풍부도 분석 결과

전체 유의한 DEG를 대상으로 분석한 결과는 다음과 같습니다.

| 분석 조건 | GO BP | GO MF | GO CC | KEGG |
|---|---:|---:|---:|---:|
| T2D | 82 | 11 | 7 | 19 |
| Combined Stress | 8 | 9 | 2 | 7 |
| Palmitate | 57 | 2 | 13 | 22 |
| Glucose | 0 | 3 | 2 | 0 |

*GO BP: Biological Process, GO MF: Molecular Function, GO CC: Cellular Component.*

각 분석 결과는 FDR < 0.05를 충족하는 유의한 항목의 개수를 나타냅니다.

또한 상향 및 하향 조절 유전자 그룹을 별도로 분석하여 발현 변화 방향에 따른 기능적 차이를 탐색하였습니다.

분석 결과는 `results/enrichment/`에 저장됩니다.

**GSE215421 전체 DEG 그룹의 결과**

| 라이브러리 | 매핑 DEG (6개 중) | 매핑 배경 | 검정 항목 | 유의 항목 |
|---|---:|---:|---:|---:|
| GO BP | 5 | 14,085 | 5,406 | 0 |
| GO MF | 4 | 11,661 | 1,147 | 0 |
| GO CC | 3 | 8,018 | 469 | 0 |
| KEGG | 3 | 7,726 | 320 | 0 |

하향 그룹은 전체 그룹과 동일하며, 상향 그룹은 DEG가 없어 검정 항목이 0개입니다. 12개 조합 모두 유의 항목이 없었지만 정상적으로 결과 및 그래프를 생성하였습니다. 이는 생물학적 차이가 없음을 증명하지 않습니다.

### 6.5 결과 해석 시 주의사항

기능적 풍부도 분석은 특정 생물학적 기능이나 경로에 해당하는 유전자들이 분석 대상에 통계적으로 많이 포함되어 있는지를 보여줍니다.

따라서 특정 경로가 실제로 활성화되거나 억제되었다는 사실을 직접 증명하는 것은 아닙니다.

## 7. 데이터 시각화 (Data Visualization)

### 7.1 Volcano Plot

Volcano plot을 활용하여 유전자별 발현 변화량과 통계적 유의성을 시각화합니다.

주요 시각화 정보는 다음과 같습니다.

- Log2 Fold Change
- Adjusted p-value
- Upregulated genes
- Downregulated genes
- Non-significant genes

이를 통해 각 조건에서 유전자 발현 변화의 분포와 방향성을 확인할 수 있습니다.

### 7.2 Enrichment Visualization

기능적 풍부도 분석 결과를 시각화하여 유의한 생물학적 과정과 경로를 확인하고, 조건별 분석 결과를 비교할 수 있도록 구성하였습니다.

관련 코드는 다음 파일에서 관리합니다.

- `src/visualize_deg.py`
- `src/visualize_enrichment.py`

## 8. 프로젝트 구조 (Project Structure)

```text
Programming-Based-Data-Analysis/
│
├── config/
│   ├── analysis_config.py
│   └── datasets/
│       ├── GSE159984.json
│       └── GSE215421.json
│
├── data/
│   └── gene_sets/
│       ├── GO_Biological_Process_2023.json
│       ├── GO_Biological_Process_2023_metadata.json
│       ├── GO_Cellular_Component_2023.json
│       ├── GO_Cellular_Component_2023_metadata.json
│       ├── GO_Molecular_Function_2023.json
│       ├── GO_Molecular_Function_2023_metadata.json
│       ├── KEGG_2021_Human.json
│       └── KEGG_2021_Human_metadata.json
│
├── src/
│   ├── run_pipeline.py
│   ├── download_data.py
│   ├── validate_data.py
│   ├── standardize_data.py
│   ├── config_loader.py
│   ├── analyze_deg.py
│   ├── enrichment_analysis.py
│   ├── visualize_deg.py
│   ├── visualize_enrichment.py
│   └── compare_conditions.py
│
├── tests/
│   ├── conftest.py
│   ├── test_generalizability.py
│   ├── test_compare_conditions.py
│   └── ...
│
├── pytest.ini
├── check_missing_deg.py
├── requirements.txt
├── .gitignore
└── README.md
```

원본 데이터(`data/raw/`)와 분석 결과(`results/`)는 GitHub 저장소에서 제외하도록 설정하였습니다.

## 9. 설치 및 실행 방법 (Installation and Execution)

### 9.1 저장소 복제

```bash
git clone https://github.com/9doook/Programming-Based-Data-Analysis_Koo-Dokyung.git
cd Programming-Based-Data-Analysis_Koo-Dokyung
```

### 9.2 Python 가상환경 생성 및 활성화

Python 3.10 이상을 권장합니다. 기존 독립 검증은 Windows/Python 3.14.7 환경에서 수행하였습니다. 다른 Python 버전 및 운영체제의 전체 실행은 별도로 검증하지 않았습니다. 인터넷 연결과 충분한 저장 공간이 필요합니다.

```bash
python -m venv .venv
```

Windows CMD:

```cmd
.venv\\Scripts\\activate
```

macOS / Linux:

```bash
source .venv/bin/activate
```

### 9.3 필수 라이브러리 설치

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

### 9.4 전체 분석 파이프라인 실행

다음 명령어 하나로 입력 데이터 확인 및 다운로드, 데이터 품질 검사, 표준화, DEG 분석, 시각화, GO/KEGG 풍부도 분석 및 결과 시각화를 순서대로 실행합니다.

```bash
python -m src.run_pipeline --config config/datasets/GSE159984.json
```

**범용성 검증 데이터 실행:**

```bash
python -m src.run_pipeline --config config/datasets/GSE215421.json
```

- 입력 데이터가 없으면 설정 파일의 GEO 다운로드 주소에서 자동으로 다운로드합니다.
- 유효한 입력 파일이 이미 있으면 다시 다운로드하지 않고 재사용합니다.
- 유전자 집합 라이브러리는 저장소에 포함된 캐시를 체크섬으로 검증하여 재사용합니다.
- 분석 중 오류가 발생하면 해당 단계와 오류 내용을 표시하고 실행을 중단합니다.
- 실행 단계별 상태와 소요 시간은 각 결과 루트의 `pipeline_report.json`에 기록됩니다.

### 9.5 분석 결과 위치

```text
results/
├── qc/                  # 데이터 품질 검사 보고서
├── standardized/        # 표준화된 입력 데이터
├── deg/                 # 전체/상향/하향 DEG 결과
├── plots/               # DEG 시각화
├── enrichment/          # GO 및 KEGG 분석 결과
├── enrichment_plots/    # 경로 분석 시각화
└── pipeline_report.json # 파이프라인 실행 기록
```

원본 GEO 데이터는 `data/raw/`에 저장되며, 생성된 결과와 원본 데이터는 `.gitignore`에 따라 GitHub 저장소에 포함되지 않습니다.

GSE215421은 `results/GSE215421/` 아래에 동일한 결과 구조를 생성하므로 기존 결과와 분리됩니다. 제외 행은 `results/GSE215421/standardized/excluded_statistics/ivf_vs_nift_excluded_statistics.csv`에 저장됩니다. 원본은 `data/raw/GSE215421/`에 저장됩니다.

### 9.6 다른 GEO 데이터 적용 방법

`config/datasets/GSE215421.json`을 복사하여 새 GEO 번호, 제목, 파일명, 다운로드 URL, 열 매핑 및 독립적인 입출력 경로를 지정합니다. 실제 제공 파일의 통계량과 식별자를 확인한 뒤 실행합니다. 다음은 검증에 사용한 실제 `input` 설정입니다.

```json
{
    "type": "precomputed_deg",
    "directory": "data/raw/GSE215421",
    "base_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE215nnn/GSE215421/suppl/",
    "files": {
        "ivf_vs_nift": "GSE215421_DESeq2_IVF_v_NIFT_results-genelist.csv.gz"
    },
    "column_mapping": {
        "gene": "ensembl_id",
        "symbol": "gene_symbol"
    },
    "missing_statistics_policy": "exclude_and_save",
    "duplicate_symbol_policy": "preserve_unique_ensembl"
}
```

- `column_mapping`: 원본 열 이름 → 표준 열 이름. 명시적 매핑 뒤 공통 별칭을 적용합니다.
- `missing_statistics_policy`: 기본값 `error`; `exclude_and_save`는 log2FC, p-value, padj가 비유한 값이거나 확률 범위를 벗어나는 행을 제외하고 별도 보존합니다. 결측값을 0으로 대체하지 않습니다.
- `duplicate_symbol_policy`: 기본값 `error`; `preserve_unique_ensembl`은 유효 통계량 행에 고유한 인간 Ensembl ID가 있을 때 중복 기호를 허용합니다.
- 필수 통계량: log2FC, p-value, padj. 유전자 기호 또는 Ensembl ID가 필요하며, GO/KEGG 분석에는 라이브러리에 매핑 가능한 유전자 기호가 필요합니다.
- 입력 형식: CSV, TSV 및 각각의 gzip 압축 파일. 전체 검정 대상 유전자 테이블을 사용해야 적절한 배경 집합을 구성할 수 있습니다.
- `output.directory`는 `results/<GEO번호>/deg`처럼 지정하여 부모 경로의 QC, 표준화, 시각화 및 풍부도 결과까지 분리합니다.

```bash
python -m src.config_loader --config config/datasets/GSE215421.json
python -m src.run_pipeline --config config/datasets/GSE215421.json
```

### 9.7 개별 분석 모듈 실행 (기존 GSE159984 전용 예시)

필요한 경우 각 단계를 개별적으로 실행할 수도 있습니다. 단, 입력 데이터 및 이전 단계의 결과 파일이 준비되어 있어야 합니다.

```bash
python -m src.download_data
python -m src.validate_data
python -m src.standardize_data --input data/raw/GSE159984_de-t2d.tsv.gz --output results/standardized/t2d.csv
python -m src.analyze_deg --config config/datasets/GSE159984.json
python -m src.visualize_deg
python -m src.enrichment_analysis --config config/datasets/GSE159984.json
python -m src.visualize_enrichment
```

### 9.8 선택적 조건 비교 분석 (Condition Comparison)

기존 7단계 파이프라인은 변경하지 않습니다. 두 개 이상의 인간 DEG 비교 조건이 있는 설정 파일을 사용하고, 먼저 기본 분석을 완료한 후 아래 명령어를 실행합니다.

```bash
python -m src.run_pipeline --config config/datasets/GSE159984.json
python -m src.compare_conditions --config config/datasets/GSE159984.json
python -m pytest tests/test_compare_conditions.py -v
```

GSE215421 설정에는 비교 조건이 하나뿐이므로 기본 파이프라인만 실행합니다. 비교 모듈은 표준화된 Ensembl ID 기반 테이블과 전체 DEG의 유의한 enrichment 결과를 사용합니다. 두 조건에서 공통으로 분석 가능한 ID를 기준으로 DEG 교집합, Jaccard 유사도, 발현 방향 일치율 및 log2FC의 Pearson/Spearman 상관계수를 계산합니다. 전체 조건의 교집합은 모든 조건에서 공통으로 분석 가능한 ID를 대상으로 합니다. 주석이 없는 행은 이 비교에서 제외됩니다.

| 결과 파일 (`results/comparison/`) | 내용 |
|---|---|
| `common_deg_summary.csv`, `common_deg_list.csv` | 쌍별 공통 DEG 수 및 목록 |
| `direction_agreement.csv` | 동일/반대 방향 및 일치율 |
| `correlation_summary.csv` | 공통 분석 대상 및 상관계수 |
| `common_pathways.csv`, `common_pathway_summary.csv` | 전체 DEG 기반 공통 유의 GO/KEGG 항목 |
| `deg_intersections.csv` | 모든 조건 공통 분석 대상의 정확한 DEG 소속 패턴 |
| `candidate_genes.csv` | 모든 조건의 공통 DEG와 발현 방향 |
| `comparison_report.json` | 비교 조건, 기준, 공통 유전자 수 및 실행 기록 |
| `intersection_plot`, `correlation_heatmap`, `candidate_gene_heatmap` | 각각 PNG 및 PDF 시각화 |

#### GSE159984 비교 분석 결과

| 비교 | 공통 DEG | 동일 방향 | 반대 방향 | 방향 일치율 | Spearman | 공통 GO/KEGG 항목 |
|---|---:|---:|---:|---:|---:|---:|
| T2D–Glucose | 8 | 3 | 5 | 37.5% | -0.080 | 0 |
| T2D–Palmitate | 70 | 19 | 51 | 27.1% | -0.057 | 34 |
| T2D–Combined Stress | 37 | 20 | 17 | 54.1% | 0.018 | 10 |
| Glucose–Palmitate | 18 | 12 | 6 | 66.7% | 0.159 | 0 |
| Glucose–Combined Stress | 41 | 39 | 2 | 95.1% | 0.299 | 0 |
| Palmitate–Combined Stress | 174 | 172 | 2 | 98.9% | 0.322 | 5 |

일치율은 두 조건 모두에서 DEG 기준을 충족한 유전자만을 분모로 사용합니다. 상관계수는 공통 분석 가능한 전체 유전자의 log2FC를 대상으로 합니다. 공통 GO/KEGG 항목은 각 라이브러리 내에서 두 조건 모두 유의한 항목의 개수를 합산한 값으로, 독립적인 생물학적 경로의 개수를 의미하지 않습니다.

모든 조건에서 공통으로 선별된 DEG는 ARG2, SLC26A4, INHBE 3개입니다.

| 유전자 | T2D log2FC | Glucose log2FC | Palmitate log2FC | Combined Stress log2FC |
|---|---:|---:|---:|---:|
| ARG2 | -0.651 | 0.640 | 1.038 | 1.421 |
| SLC26A4 | 1.003 | 1.679 | -0.897 | 1.555 |
| INHBE | 0.845 | 2.413 | 1.891 | 2.896 |

INHBE(ENSG00000139269)는 적용한 DEG 기준에서 네 조건 모두 유의하게 상향 조절된 유일한 공통 유전자입니다. 후속 연구 후보로 제시하지만, 질병의 원인이나 치료 표적임을 입증한 것은 아닙니다. 팔미테이트는 T2D와 공통 DEG 및 공통 기능적 항목이 가장 많았으나 공통 DEG의 상당수가 반대 방향이었습니다. 모든 스트레스 조건에서 T2D와의 전체 log2FC 상관관계는 매우 약했습니다. 방향 일치율의 조건 간 차이, 교집합의 통계적 유의성 및 상승적 상호작용은 별도로 검정하지 않았습니다. 비교 결과는 각 원본 대비의 정의와 분석 가정에 의존합니다.

## 10. 재현성 및 자동화 테스트 (Reproducibility and Testing)

테스트는 데이터나 분석 결과가 아직 생성되지 않은 새 Clone 환경에서도 실행할 수 있도록 단위 테스트와 실제 데이터 기반 통합 테스트를 구분합니다.

### 10.1 새로 다운로드한 환경의 기본 테스트

```bash
python -m pytest -v
```

- 단위 테스트는 실제 GEO 데이터 다운로드 없이 실행합니다.
- 실제 입력 데이터와 분석 결과가 필요한 통합 테스트는 전체 파이프라인 실행 전까지 자동으로 건너뜁니다.
- 건너뛴 테스트는 실패로 처리되지 않으며, 실행에 필요한 파일이 없다는 이유가 표시됩니다.

### 10.2 전체 파이프라인 실행 후 통합 테스트

먼저 9.4의 전체 파이프라인 명령어를 실행한 다음 아래 명령어를 실행합니다.

```bash
python -m pytest -v
```

필요한 원본 데이터와 결과 파일이 모두 존재하면 단위 테스트와 통합 테스트를 함께 실행합니다.

### 10.3 주요 검증 항목

- 설정 파일 로딩 및 경로 검증
- GEO 데이터 다운로드 및 gzip 무결성 검사
- 필수 컬럼 및 수치 데이터 형식 검사
- 결측값 및 중복 유전자 처리
- DEG 선별 기준과 발현 방향 분류
- 주석이 없는 유전자 보존
- DEG 결과와 표준화 입력 데이터의 일관성
- GO 및 KEGG 분석 조합과 결과 파일 검증
- Volcano plot 및 enrichment 시각화 검증
- 오류 및 잘못된 입력에 대한 예외 처리

현재 자동화 테스트는 총 **252개**입니다(기존 238개 + 범용성 테스트 6개 + 조건 비교 테스트 8개). 입력 및 결과 파일이 없는 환경에서는 124개 통과, 128개 건너뜀을 예상합니다. 이 수치는 비교 모듈을 추가한 최신 버전의 새 Clone에서 별도로 확인해야 합니다.

| 검증 환경 | 확인 결과 |
|---|---|
| 기존 GitHub 커밋 `ee3568d` 새 Clone | 238 passed |
| 범용성 개선 커밋 `24d4cf0` 새 Clone (2026-11-29, Windows, Python 3.14.7) | 분석 전 116 passed, 128 skipped; 분석 후 244 passed |
| 동일 환경의 의존성 검사 | No broken requirements found |
| GSE159984 / GSE215421 | 각각 7단계 성공, 47.053초 / 20.407초 |
| GSE215421 제외 행 CSV | 5,051행 확인 |
| 비교 모듈 추가 개발 환경 | GSE159984 기본 분석 및 비교 분석 성공, 252 passed |

실행 시간은 해당 환경에서 측정한 값이며 일반적인 성능 보장을 의미하지 않습니다. 실행 보고서의 첫 단계는 다운로드 또는 재사용을 함께 기록합니다. 전체 통합 테스트에는 GSE159984 입력 및 결과가 필요합니다. 비교 모듈을 포함한 새 GitHub 버전의 독립 검증은 위 기본 파이프라인 검증과 구분합니다.

## 11. 연구의 한계 및 해석상의 주의점 (Limitations)

본 프로젝트의 결과를 해석할 때 다음 사항을 고려해야 합니다.

1. **Bulk Transcriptomic Data**

   본 데이터는 인간 췌도 조직의 Bulk Transcriptomic Data를 활용합니다. 따라서 관찰된 유전자 발현 변화가 췌도 내 베타세포에서만 발생했다고 단정할 수 없습니다.

2. **상관관계와 인과관계**

   T2D와 대사 스트레스 조건 사이에서 공통적으로 나타나는 유전자 발현 변화는 연관성을 보여줄 뿐, 직접적인 인과관계를 증명하지 않습니다.

3. **Pathway Enrichment의 해석**

   기능적 풍부도 분석 결과는 특정 생물학적 경로에 속하는 유전자가 통계적으로 풍부하게 나타나는지를 보여줍니다. 실제 경로의 활성화 또는 억제 여부를 직접 측정한 것은 아닙니다.

4. **복합 대사 스트레스의 상승 효과**

   포도당과 팔미테이트의 복합 처리 조건에서 더 많은 DEG가 확인되었다고 해서 두 요인의 상승적 상호작용이 입증되는 것은 아닙니다.

   이를 검증하려면 별도의 통계적 상호작용 분석 모델이 필요합니다.

5. **기존 차등 발현 분석 결과 활용**

   본 프로젝트는 GEO에서 제공하는 기존 차등 발현 분석 결과를 활용하므로, 원본 데이터 생성 및 통계 분석 과정의 가정과 한계에 영향을 받습니다.

6. **범용성의 적용 범위**

   검증 범위는 인간의 사전 계산된 DEG 테이블 2개 연구이며, 모든 GEO 데이터 형식, 다른 생물종, 원시 FASTQ/Count 분석을 지원한다고 볼 수 없습니다. 결측 통계량 제외는 검정 가능 배경을 제한하며 유전자 기호 중복 제거 및 매핑 손실도 경로 해석에 영향을 줄 수 있습니다.

## 12. 향후 연구 방향 (Future Directions)

향후 다음과 같은 분석을 추가적으로 진행할 수 있습니다.

- 공통 DEG 및 경로 결과의 독립 코호트 검증
- INHBE 등 후보 유전자의 세포 유형별 발현 및 기능 검증
- 포도당과 팔미테이트 사이의 통계적 상호작용 분석
- 췌도 베타세포 기능 저하와 관련된 후보 유전자 탐색
- 추가적인 생물학적 경로 및 유전자 네트워크 분석

## 13. 참고 자료 (References)

1. NCBI Gene Expression Omnibus: [GSE159984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159984)
2. Enrichr: [Gene Set Enrichment Analysis](https://maayanlab.cloud/Enrichr/)
3. GSEApy: [Documentation](https://gseapy.readthedocs.io/)
4. NCBI Gene Expression Omnibus: [GSE215421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215421)

---

**프로젝트 주제:** 제2형 당뇨병 및 대사 스트레스 조건에서의 인간 췌도 유전자 발현 변화 분석

**분석 목표:** Python 기반 생물정보학 분석을 통해 당뇨병 및 대사 스트레스와 관련된 차등 발현 유전자와 생물학적 경로를 탐색합니다.
