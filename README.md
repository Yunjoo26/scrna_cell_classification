이 프로젝트는 단일세포 RNA 시퀀싱(scRNA-seq) 데이터를 다루는 웹 애플리케이션입니다
### 1. 10x Genomics 표준 3종 파일 구조
단일세포 발현 행렬은 보통 **희소 행렬(Sparse Matrix)** 형태로 저장되며, 세 가지 파일이 한 세트로 구성됩니다.
* **`matrix` (`.mtx` / `.mtx.gz`)**: 행(Row)은 유전자, 열(Column)은 개별 세포(Barcode)를 나타내며, 각 칸에는 해당 세포에서 해당 유전자가 관측된 발현량(Count)이 기록됩니다.
* **`genes` 또는 `features` (`.tsv` / `.tsv.gz`)**: 행렬의 각 행에 대응하는 유전자 ID와 유전자 심볼(예: `Ins1`, `Cd8a`) 목록입니다.
* **`barcodes` (`.tsv` / `.tsv.gz`)**: 행렬의 각 열에 대응하는 개별 세포 식별자(바코드) 목록입니다.

### 2. 왜 QC(품질 관리)와 CP10K 정규화가 필요한가?
* **품질 관리(QC, Quality Control)**: 시퀀싱 데이터에는 세포가 손상되었거나 빈 액적(Empty droplet)에서 나온 잡음 데이터가 섞여 있을 수 있습니다. 본 코드에서는 각 세포에서 발현이 관측된 유전자 수(`detected_genes`)를 세어 `min_genes`(기본값 `200`) 미만인 세포를 제외합니다.
* **CP10K 정규화(Counts Per 10,000)**: 세포마다 시퀀싱된 총 RNA 양(`Total_UMI`)이 다르기 때문에 원시 발현량(Raw count)을 그대로 비교하면 왜곡이 생깁니다. 각 세포의 총 발현량을 `10,000`으로 맞춘 뒤(`raw * (10000 / max(total_umi, 1))`) 계산하여 세포 간·그룹 간 발현 수준을 동일한 기준으로 비교합니다.

### 3. 마커 유전자(Marker Gene) 기반 세포 유형 판별 원리
* 특정 세포 유형에서 특징적으로 발현되는 유전자들을 **마커(Marker)**로 정의합니다.
* 지정된 마커 유전자들의 `CP10K` 값을 합산해 세포별 점수를 계산하고, 가장 높은 점수를 보인 세포 유형을 후보로 잡습니다.
* 최고 점수가 `cp10k_thresh`(기본값 `50.0`) 이상이면 해당 세포 유형으로 할당하고, 기준에 미달하면 `Other / Unclassified`로 분류합니다.

### 4. 유전자명 대소문자 및 생물 종 표기 주의점
* 코드 내부에서 유전자 이름 매칭 시 `.lower()`를 사용해 대소문자 차이를 흡수하도록 처리했습니다.
* 다만 기본 프리셋(`CELL_MARKER_PRESETS`)의 유전자 심볼은 마우스(Mouse) 표기(`Ins1`, `Cd8a`, `Gfap` 등) 기준으로 작성되어 있으므로, 휴먼(Human) 등 다른 종 데이터를 분석할 때는 **사용자 직접 추가** 기능을 통해 해당 종에 맞는 마커 유전자를 입력하는 것이 좋습니다.

---

## 🔍 코드 상세 구조 설명 (`scrna_web_app.py`)

코드는 크게 **설정 및 프리셋 정의 → 데이터 로더 → 핵심 분석 엔진 → Streamlit UI 및 시각화/내보내기**의 4개 영역으로 구성되어 있습니다.

### 1. `CELL_MARKER_PRESETS` (조직·질병별 기본 마커 사전)
* **췌장 / 당뇨병 모델**: `Beta_cell`, `Alpha_cell`, `Delta_cell`, `PP_cell`, `Acinar_cell`, `Ductal_cell`, `Endothelial_cell`, `Macrophage`
* **면역계 / 종양 미세환경**: `CD8_T_cell`, `CD4_T_cell`, `Treg_cell`, `B_cell`, `NK_cell`, `Macrophage`, `Dendritic_cell`, `Neutrophil`
* **뇌 / 신경퇴행성 질환**: `Excitatory_Neuron`, `Inhibitory_Neuron`, `Dopaminergic_Neuron`, `Astrocyte`, `Microglia`, `Oligodendrocyte`, `OPC`
* 딕셔너리 구조(`{"세포 유형명": ["마커1", "마커2"]}`)로 되어 있어 프리셋 추가나 수정이 직관적입니다.

### 2. 데이터 입출력 함수
* `load_10x_from_folder(folder_path)`: 지정된 폴더에서 `.mtx`, `genes`/`features`, `barcodes` 파일을 찾아 `scipy.io.mmread(...).tocsc()`와 `pandas.read_csv()`로 읽어옵니다.
* `load_10x_from_tar(uploaded_file)`: Streamlit으로 업로드된 `.tar.gz` 파일을 임시 폴더(`tempfile.TemporaryDirectory`)에 압축 해제하고, 내부에 `.gz` 단일 파일이 있으면 추가로 압축을 푼 뒤 `load_10x_from_folder()`를 호출합니다. 처리가 끝나면 임시 폴더는 자동으로 정리됩니다.

### 3. `analyze_sc_dataset(...)` (전처리 및 세포 분류 함수)
1. **QC 필터링**: `(matrix > 0).sum(axis=0).A1 >= min_genes` 조건으로 통과 세포 마스크(`valid_mask`)를 생성해 행렬과 바코드를 필터링합니다.
2. **정규화 및 마커 점수 계산**: 세포별 총 UMI(`total_umi`)를 구해 스케일 팩터(`10000.0 / np.maximum(total_umi, 1)`)를 계산하고, 선택된 세포 유형별 마커의 정규화 발현량을 누적합니다.
3. **결과 데이터프레임 생성**: 각 세포의 `Barcode`, `Group`, `Total_UMI`, 유형별 `_CP10K` 점수, 최종 `Cell_Type` 컬럼을 담은 `df_res`와 매칭된 마커 목록(`matched_info`)을 반환합니다.

### 4. Streamlit UI, 비교표, 그래프 및 다운로드
* **1단계 (데이터 입력)**: `.tar.gz` 파일 업로드 방식과 서버/로컬 폴더 경로 지정 방식 중 선택할 수 있습니다.
* **2단계 (세포 유형 및 파라미터 선택)**: 프리셋 선택, 체크박스 다중 선택, 커스텀 세포/마커 추가, `min_genes` 및 `cp10k_thresh` 설정을 제공합니다.
* **3단계 (실행 및 결과 제공)**:
  * **요약 비교표(`df_summary`)**: `G1_Control`과 `G2_Treatment` 각각의 세포 수, 비율(%), 해당 세포군 내 평균 마커 `CP10K`를 계산해 보여줍니다.
  * **2단 막대그래프**: 왼쪽에는 **세포 유형 비율(%)**, 오른쪽에는 **분류된 세포 내 평균 마커 발현량(CP10K)**을 나란히 시각화합니다.
  * **파일 다운로드**: 요약 비교표 CSV, 전체 개별 세포 분류 결과 CSV, 300 DPI PNG 그래프 이미지를 내려받을 수 있습니다.
