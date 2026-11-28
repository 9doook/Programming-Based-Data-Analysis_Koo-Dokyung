# GSE159984: 제2형 당뇨병 및 대사 스트레스 조건에서의 췌도 전사체 분석

## 1. 프로젝트 개요 (Project Overview)

본 프로젝트는 NCBI Gene Expression Omnibus(GEO)에 공개된 GSE159984 데이터를 활용하여 제2형 당뇨병(Type 2 Diabetes Mellitus, T2D)과 대사 스트레스 조건에서 나타나는 인간 췌도(Human Pancreatic Islets)의 유전자 발현 변화를 분석합니다.

주요 목적은 T2D 환자의 췌도에서 나타나는 차등 발현 유전자(Differentially Expressed Genes, DEGs)를 확인하고, 이를 포도당(Glucose) 및 팔미테이트(Palmitate)에 의한 대사 스트레스 조건과 비교하는 것입니다.

Python을 기반으로 데이터 다운로드, 품질 검사, 데이터 표준화, 차등 발현 유전자 선별, 기능적 풍부도 분석 및 시각화 과정을 자동화하였습니다.

본 프로젝트는 원시 RNA-seq 데이터로부터 새로운 차등 발현 분석을 수행하는 것이 아니라, GEO에 공개된 기존 차등 발현 분석 결과를 활용하는 2차 분석(Secondary Analysis) 프로젝트입니다.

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

5. **기능적 풍부도 분석 (Functional Enrichment Analysis)**
   - Gene Ontology 분석
   - KEGG pathway 분석
   - 전체, 상향 및 하향 조절 유전자 그룹별 분석

6. **데이터 시각화 (Data Visualization)**
   - Volcano plot 생성
   - 기능적 풍부도 분석 결과 시각화

7. **자동화 테스트 (Automated Testing)**
   - 분석 함수 검증
   - 결과 파일의 일관성 확인
   - 예외 상황 및 결측 데이터 처리 검증

## 5. 차등 발현 유전자 분석 (Differential Expression Analysis)

### 5.1 DEG 선별 기준

차등 발현 유전자는 다음 두 가지 기준을 모두 충족하는 경우 선별합니다.

| 분석 지표 | 선별 기준 |
|---|---|
| Adjusted p-value (`padj`) | < 0.05 |
| Absolute log2 Fold Change (`|log2FC|`) | > 0.58 |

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

따라서 위 표의 원본 데이터 기반 DEG 수와 표준화된 분석 결과의 DEG 수 사이에는 차이가 발생할 수 있습니다.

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

4개 데이터셋, 3개 유전자 그룹, 4개 유전자 집합 라이브러리를 조합하여 총 48개의 분석을 수행합니다.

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
│       └── GSE159984.json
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
│   ├── download_data.py
│   ├── validate_data.py
│   ├── standardize_data.py
│   ├── config_loader.py
│   ├── analyze_deg.py
│   ├── enrichment_analysis.py
│   ├── visualize_deg.py
│   └── visualize_enrichment.py
│
├── tests/
│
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

### 9.2 가상환경 생성

```bash
python -m venv .venv
```

Windows 환경에서 가상환경 활성화:

```bash
.venv\Scripts\activate
```

### 9.3 라이브러리 설치

```bash
python -m pip install -r requirements.txt
```

### 9.4 차등 발현 분석 실행

표준화된 입력 파일이 준비된 상태에서 다음 명령어를 실행합니다.

```bash
python -m src.analyze_deg --config config/datasets/GSE159984.json
```

### 9.5 기능적 풍부도 분석 실행

DEG 분석 결과와 필요한 유전자 집합 데이터가 준비된 상태에서 다음 명령어를 실행합니다.

```bash
python -m src.enrichment_analysis --config config/datasets/GSE159984.json
```

### 9.6 자동화 테스트 실행

```bash
python -m pytest -v
```

## 10. 재현성 및 자동화 테스트 (Reproducibility and Testing)

본 프로젝트는 분석 결과의 신뢰성과 코드의 안정성을 확보하기 위해 자동화 테스트 체계를 구축하였습니다.

주요 검증 항목은 다음과 같습니다.

- 설정 파일 로딩 및 검증
- 데이터 다운로드 및 처리
- 필수 컬럼 및 데이터 형식 검사
- 차등 발현 유전자 선별 기준 검증
- 상향 및 하향 조절 유전자 분류
- 결측 유전자 주석 처리
- DEG 결과 파일의 일관성 검증
- 기능적 풍부도 분석 입력 검증
- 시각화 결과 및 분류 검증
- 예외 상황 및 잘못된 데이터 처리

### 최종 테스트 결과

**235 passed**

최신 코드와 테스트 파일을 새로운 Git 저장소로 복제한 환경에서도 전체 자동화 테스트가 통과하였습니다.

이를 통해 프로젝트의 주요 분석 기능과 결과 파일의 일관성을 검증하였습니다.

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

## 12. 향후 연구 방향 (Future Directions)

향후 다음과 같은 분석을 추가적으로 진행할 수 있습니다.

- 네 가지 조건 사이의 공통 및 조건 특이적 DEG 비교
- T2D와 복합 대사 스트레스 조건에서 공통으로 나타나는 생물학적 경로 탐색
- 포도당과 팔미테이트 사이의 통계적 상호작용 분석
- 췌도 베타세포 기능 저하와 관련된 후보 유전자 탐색
- 추가적인 생물학적 경로 및 유전자 네트워크 분석

## 13. 참고 자료 (References)

1. NCBI Gene Expression Omnibus: [GSE159984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159984)
2. Enrichr: [Gene Set Enrichment Analysis](https://maayanlab.cloud/Enrichr/)
3. GSEApy: [Documentation](https://gseapy.readthedocs.io/)

---

**프로젝트 주제:** 제2형 당뇨병 및 대사 스트레스 조건에서의 인간 췌도 유전자 발현 변화 분석

**분석 목표:** Python 기반 생물정보학 분석을 통해 당뇨병 및 대사 스트레스와 관련된 차등 발현 유전자와 생물학적 경로를 탐색합니다.
