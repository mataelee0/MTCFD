# MTCFD — Linux용 소스 배포판

다성분 합금 레이저 용융 해석용 MPI 솔버다. 기본 예제는 Al–Cu–Mg–Zn이다. OpenFOAM 10의 선별한 라이브러리와 wmake, LaserbeamFoam의 광선 추적 코드, 사용자 MTCFD 방정식을 함께 빌드한다. 별도의 OpenFOAM 환경 설정이나 외부 솔버 설치는 필요 없다. Linux x86-64, GCC, Open MPI, 64비트 실수와 32비트 격자 인덱스를 기준으로 한다.

## 저장소 구성

| 폴더 | 내용 |
|---|---|
| `src/` | MTCFD 솔버, 모델, 분석 모듈 및 내장 OpenFOAM 10 |
| `case/` | 기본 예제와 초기장 |
| `scripts/` | 빌드·설치·실행 스크립트, 환경 설정과 `scripts/tests/` 검증 코드 |

[설치](#install) · [실행](#run) · [코드 구성](#code) · [CSV 분석](#analysis) · [검증 기록](#validation) · [라이선스](#licenses)

### 소스 위치

- `src/OpenFOAM-10/`에 내장 OpenFOAM 소스, wmake, 라이브러리와 유틸리티가 있다. 빌드 후 `WM_PROJECT_DIR`은 활성화한 설치본 또는 소스의 이 경로를 가리킨다.

- `src/analysis/`에서 스텝별 CSV 기록과 질량 수지 계산을 확인한다.

- `src/solver/MTCFD.C`에서 시간 적분과 PIMPLE 계산 순서를 확인한다.
- `src/solver/createFields.H`와 `createSpeciesFields.H`에서 입력과 초기화를, `updateProperties.H`에서 물성 갱신을 확인한다.
- `src/solver/activity.H`, `evaporation.H`, `alphasEqn.H`는 활동도, 증발, 원소 수송과 조성 집계를 담당한다.
- `src/thermodynamics/`에 TDB 파서, `src/transportModels/`에 점도 및 상간 수송 모델, `src/laser/`에 레이저 열원 모델이 있다.

<a id="install"></a>

## 1. 빌드 및 설치

Ubuntu 22.04 또는 WSL2 Ubuntu에서 저장소를 복제한 뒤 소스 최상위 디렉터리로 이동한다. 대소문자와 심볼릭 링크를 지원하는 Linux 파일시스템을 사용한다. 소스와 설치 경로에는 공백이나 콜론을 넣지 않는다.

~~~bash
sudo apt update
sudo apt install -y build-essential flex bison zlib1g-dev libopenmpi-dev openmpi-bin libscotch-dev libptscotch-dev python3
make check
make JOBS=10
make audit
sudo make install
~~~

기본 설치 위치는 `/opt/MTCFD`다. 관리자 권한은 패키지 설치와 시스템 경로 복사에만 사용한다. 빌드와 계산은 일반 사용자로 실행한다. JOBS는 병렬 컴파일 수로 MPI 프로세스 수와 별개다. 메모리가 부족하면 `make JOBS=2`로 재개한다.

설치본에는 bin, lib, src, etc, scripts와 예제 case가 포함된다. 계산 결과와 빌드 중간 파일은 제외한다. 설치 대상은 아직 존재하지 않는 절대경로로 지정한다. 기존 설치를 덮어쓰지 않으므로 업데이트할 때는 새 PREFIX를 사용한다. 소스 변경과 재빌드는 원래 개발 디렉터리에서 진행한다.

### 환경 활성화

설치 스크립트가 `scripts/bashrc`를 설치본의 `etc/bashrc`로 복사한다. 설치 없이 빌드한 소스에서 실행하려면 저장소 최상위에서 `source scripts/bashrc`를 실행한다. 이때 예제는 `$MTCFD_ROOT/case`에 있다.

새 Bash 터미널에서 다음 명령을 실행한다.

~~~bash
source /opt/MTCFD/etc/bashrc
echo "$MTCFD_ROOT $MTCFD_VERSION"
command -v MTCFD blockMesh setFields decomposePar reconstructPar
~~~

관리자 권한 없이 설치할 때는 위의 `sudo make install`과 활성화 명령 대신 다음 두 줄을 사용한다.

~~~bash
make install PREFIX="$HOME/opt/MTCFD"
source "$HOME/opt/MTCFD/etc/bashrc"
~~~

`MTCFD_APPBIN`, `MTCFD_LIBBIN`, `MTCFD_SRC`는 설치본의 bin, lib, src를 가리킨다. 활성화하면 현재 셸의 PATH에서 설치본이 우선되고 LD_LIBRARY_PATH는 내장 라이브러리 경로로 설정된다. 다른 OpenFOAM 버전은 별도 터미널에서 사용한다. 사용자 .bashrc는 자동으로 수정하지 않는다.

### 설치본으로 계산

`MTCFD_RUN`은 `~/MTCFD/run`이다. 설치 디렉터리에 결과를 쓰지 않도록 예제를 새 작업 폴더에 복사한다. 아래는 본 계산이며 짧은 테스트는 2절을 참고한다.

~~~bash
mkdir -p "$MTCFD_RUN"
(
    set -e
    mkdir "$MTCFD_RUN/case01"
    cd "$MTCFD_RUN/case01"
    cp -R "$MTCFD_ROOT"/tutorials/case/{0,constant,system} .
    blockMesh
    decomposePar
    mpirun -np 10 MTCFD -parallel
    reconstructPar -latestTime
    touch solution.foam
)
~~~

기존 case01이 있으면 새 이름을 사용한다. MPI 프로세스 수를 바꾸면 system/decomposeParDict의 numberOfSubdomains도 맞춘다. 기본 예제에서 `setFields`는 분말 분포를 덮어쓰므로 실행하지 않는다.

<a id="run"></a>

## 2. 소스 디렉터리에서 빠른 실행 확인

설치 없이도 빌드한 소스 디렉터리에서 다음 명령을 사용할 수 있다. 2절과 3절의 make 명령은 모두 소스 디렉터리 기준이다.

~~~bash
make test
~~~

기본값은 NP=10, STEPS=3이다. case의 복사본으로 test를 만들고 blockMesh → decomposePar → MPI 계산을 차례로 수행한다. 기존 test가 있으면 새 폴더 이름에 시각을 붙인다. 내부 셀 수는 2,592,000개다. 10개의 독립된 코어가 보이지 않으면 make test NP=4처럼 조정한다. 작은 격자를 쓰는 예제가 아니므로 충분한 RAM과 디스크가 필요하다. 3스텝은 시작 및 연성 계산을 확인하는 용도다.

* log.mesh에서 nCells를, log.decompose에서 각 processor의 셀 수를 확인한다.
* log.solve에서 nProcs, Time, Courant 수, 잔차와 End를 확인한다.
* 분석값은 계산 폴더의 `postProcessing/MTCFD.csv`에 한 스텝당 한 행씩 저장한다. 원소별 massLoss_kg는 계산장 질량 감소, netLoss_kg는 순유출을 제외한 감소, modelEvap_kg는 증발식의 예측이다. 음수는 질량 증가다. 누적값은 재시작 구간(segment)별로 구분한다. [전체 열 설명](#analysis)
* 테스트 전용 설정은 고정 시간 간격 1e-7 s, 마지막 스텝 바이너리 출력이다. case의 본 계산 설정은 바꾸지 않는다.
* 로그는 작업 폴더에 저장된다. 새 터미널에서 tail -f test/log.solve로 진행을 볼 수 있다.

## 3. 본 계산과 결과 병합

~~~bash
make run NP=10
~~~

production 디렉터리를 별도로 만든다. 제공된 본 계산은 0.0032 s까지 가변 시간 간격으로 수행한다. 출력량과 실행 시간이 크므로 테스트 후 별도로 시작한다. 계산 종료 후 실제 작업 폴더 이름으로 다음 명령을 실행한다.

~~~bash
./scripts/isolated -c 'source scripts/env.sh; "$FOAM_APPBIN/reconstructPar" -case production -latestTime'
touch production/solution.foam
~~~

ParaView에서 solution.foam을 연다. make run을 반복하면 새 케이스를 생성한다. 기존 계산을 이어서 수행하는 명령은 아니다.

## 4. 입력과 변경 범위

| 변경할 내용 | 파일 | 주의점 |
|---|---|---|
| 레이저 출력 | case/constant/timeVsLaserPower | 시간 s, 출력 W. 예제는 300 W |
| 이동 궤적 | case/constant/timeVsLaserPosition | 시간 s, 좌표 m. 예제의 주행 구간 속도는 0.5 m/s |
| 반경과 파장 | case/constant/LaserProperties | 45 μm 반경과 1.064 μm 파장을 m 단위로 입력 |
| 물성 | case/constant/physicalProperties.metal 및 .gas | 온도 단위 K. 점도와 비저항 등 표의 유효 범위를 확인 |
| 금속 분포 | case/0/alpha.metal | 사용자 분말 분포. setFields 또는 initial/ 복사로 덮어쓰지 않는다 |
| 격자 | case/system/blockMeshDict | convertToMeters 1e-3. 셀 수뿐 아니라 순서와 공간 배치도 초기장과 맞아야 한다 |
| 수치 기법과 수렴 | case/system/fvSchemes, fvSolution | 기본 Euler, laminar, 외부 반복 1회 |
| 액상 L 계수 | case/constant/thermodynamics/AlCuMgZn.tdb | 이원계 및 삼원계 PARAMETER L |
| 합금 물성, 초기 조성 | case/constant/alloyProperties | elements 순서. 기판과 분말의 중량분율 합은 각각 1 |
| 분말층과 깊이 기준 | case/constant/alloyProperties | powderYmin ≤ y < powderYmax, 깊이 기준 surfaceY (m) |
| 유동 감쇠 및 계면 기준 | case/constant/alloyProperties | Darcy 계수와 alpha 임계값. 0 ≤ alphaGasLow < alphaGasHigh ≤ 1 |

### 원소 목록과 물성

`constant/alloyProperties`의 `elements (Al Cu Mg Zn);`가 원소 종류, 개수, 배열 순서와 필드 이름을 결정한다. 원소별 목록 latentHeatGas, vaporTemperature, molarMass, density, substrateWeights, powderWeights에 같은 순서로 한 값씩 입력한다. 중량분율은 0~1 범위이고 기판과 분말 각각의 합이 1이어야 한다. 원소명은 영문자로 쓰고 중복을 피한다. 원소 하나만 지정하면 상호작용 계산은 생략한다.

다른 합금으로 바꿀 때는 아래 TDB 파일과 합금의 평균 물성도 해당 재료에 맞춘다. 원소 목록을 변경했다면 새 케이스의 0 시점에서 시작한다. 기존 저장 필드를 다른 원소 구성으로 재해석하지 않는다. 예제 system/fvSchemes는 원소별 수송에 공통 upwind 설정을 사용한다.

- physicalProperties.metal에 상 목록 phases (metal gas), 표면장력 sigma, 온도 기울기 dsigmadT, 합금 밀도와 열물성, 고상선과 액상선을 둔다. 액상 조성 집계와 최대 액상률 갱신에는 T > Tsolidus 조건을 적용한다. 기본 고상선은 805 K다.
- physicalProperties.gas에 주변 압력 p0 (Pa)와 기체 물성을 둔다. gasMolarMass는 기존 alloyProperties에 유지한다.
- 기존 케이스를 이관할 때는 phaseProperties의 phases, sigma, dsigmadT를 금속 파일로, p0를 기체 파일로 옮긴다. Tvap, Mm, LatentHeatVap의 단일 대표값은 사용하지 않는다. 원소별 값은 alloyProperties를 확인한다. 기존 alloyProperties에 elements를 추가하고 새 fvSchemes의 원소 공통 규칙을 적용한다. 기존 설치에서 업데이트할 때는 내장 twoPhaseMixture 라이브러리도 바뀌므로 소스에서 `make`를 실행한다.

### L 계수 입력

`constant/alloyProperties`에 아래 설정을 두고 액상 상호작용 계수는 해당 TDB에서 수정한다. 입력 변경 후 재컴파일 없이 솔버를 다시 시작한다. 각 MPI 프로세스는 시작할 때 케이스 공통 constant에서 파일을 한 번 읽는다.

~~~text
thermodynamics
{
    type TDB;
    database "thermodynamics/AlCuMgZn.tdb";
    phase LIQUID;
}
~~~

database는 constant 기준 상대경로다. 이 설정과 기존 binary/ternary 블록을 동시에 쓸 수 없다. 기존 블록을 그대로 두면 이전 형식으로 동작한다. TDB로 전환하려면 직접 수정했던 계수를 TDB로 옮기고 두 블록을 위 설정으로 교체한다. 설치본에서 예제 파일을 가져오려면 계산 폴더에서 다음을 실행한다. 기존 파일은 덮어쓰지 않는다.

~~~bash
cp -n "$MTCFD_ROOT/case/constant/alloyProperties" constant/
mkdir -p constant/thermodynamics
cp -n "$MTCFD_ROOT/case/constant/thermodynamics/AlCuMgZn.tdb" constant/thermodynamics/
~~~

`substrateWeights`와 `powderWeights`는 0 시점 초기화용이다. 재시작 시에는 저장된 원소장을 사용한다. 분말층 범위는 조성 배정에만 쓰이며 분말 형상은 0/alpha.metal이 결정한다. initialDC는 운동량 계산 전에 쓰는 초기값이며 이후 DC는 매번 다시 계산한다.

### TDB 입력 범위

단일 부격자 액상에 대한 PARAMETER L 발췌 파일을 사용한다. 아래는 기본 Mg–Zn 0차 항이다. 기본 파일의 298.15 K 이상 6000 K 미만은 기존 계수에 임의로 지정한 계산 구간이다. 물리적 유효 범위는 원자료에서 별도로 확인해야 한다.

~~~text
$ T in K, L in J/mol
PARAMETER L(LIQUID,MG,ZN;0) 298.15
 -77729.24+680.52266*T-95*T*LN(T)+0.04*T**2; 6000 N !
~~~

- 식은 상수, T, LN(T)의 곱과 몫을 더하거나 뺀다. 곱셈은 *로 쓴다. 예를 들어 `T**(-1)`, `T**0.5`, `T*LN(T)`, `LN(T)**2`를 지원한다. 로그 지수는 0 이상의 정수다. 일반 괄호식, FUNCTION 참조, 다중 부격자, G 파라미터 및 상평형 계산은 지원하지 않는다. 전체 상용 DB 대신 필요한 L 항만 추출한다.
- 구간 예시 `PARAMETER L(LIQUID,AL,CU;0) 300 1+T; 1000 Y 2*T; 6000 N !`에서 1000 K부터 두 번째 식을 쓴다. 하한은 포함하고 상한은 제외한다. 활동도 계산 시 구간 밖이면 중단한다. $ 뒤부터 줄 끝까지는 주석이다.
- TDB의 원소명은 elements와 대소문자 구분 없이 대응한다. 선택한 상에 목록 밖의 원소가 있으면 중단한다. 이원계 차수 n은 0~1024이며 (Xi-Xj)의 n차 항이다. 역순으로 입력된 홀수 차수는 부호를 바꾼다. 삼원계 차수 0, 1, 2는 입력 순서의 원소별 Muggianu 가중항이고 0차만 있을 때는 공통항이다. 누락된 상호작용은 0이다.
- 파서 단위 테스트는 소스 최상위에서 `make test-tdb`로 실행한다.

### 기존 binary/ternary 형식

각 L 함수는 `(c p q)` 항들의 합이다. 한 항은 `c × T^p × [ln(T)]^q`이며 T는 K 단위 수치, ln은 자연로그, 전체 L의 단위는 J/mol이다. p는 음수와 소수를 포함한 실수, q는 0 이상의 정수다. 예를 들어 `(5 0 1)`은 5 ln(T), `(5 1 1)`은 5 T ln(T), `(5 -1 0)`은 5/T다.

~~~text
MgZn
{
    L0 ((-77729.24 0 0) (680.52266 1 0) (-95 1 1) (0.04 2 0));
    L1 ((3674.72 0 0) (0.57139 1 0));
    L2 ((-1588.15 0 0));
}
~~~

- binary의 L0~L3은 각각 조성차 `(Xi-Xj)`의 0~3차 계수다. 위 MgZn의 L0은 `-77729.24 + 680.52266 T - 95 T ln(T) + 0.04 T²`이다. 홀수 차수의 부호가 바뀌지 않도록 원소 순서를 유지한다.
- ternary에는 공통항 `base`와 원소명별 항을 같은 형식으로 쓴다. 예를 들어 AlCuZn의 Al 항에는 `XAl + (1-XAl-XCu-XZn)/3`이 곱해진다.
- elements 순서에 따른 모든 이원계와 삼원계 블록을 유지한다. 기본 예제는 각각 6개와 4개다. 상호작용이 없으면 `AlCuMg {}`처럼 빈 블록으로 두고, 블록 안에서 생략한 항은 0으로 처리한다.
- 계수 변경 시 적용 온도 범위와 단위를 확인한다.

입력 사전만 바꾸면 다음 실행부터 반영된다. OpenFOAM 기반 코드를 바꿨다면 make로 전체 의존성을 다시 확인한다. 모듈 지도와 검증 한계는 [코드 구성](#code)을 참조한다.

## 5. 배포본 검증

* 소스 버전은 `make version`으로 확인한다. 설치본은 환경 활성화 후 `echo "$MTCFD_VERSION"`으로 확인한다.
* 배포용 격자는 fastMerge true를 사용한다. 제공된 blockMeshDict에서 기존 격자의 points, faces, owner, neighbour, boundary 다섯 파일이 ASCII 출력 기준 원본과 동일했다. 다른 격자로 바꾸면 이 검증은 적용되지 않는다.
* [검증 기록](#validation)에서 10코어 초기장 및 고온 테스트 결과를 확인할 수 있다.

<a id="code"></a>

## 코드 구성

### 경계와 출처

* src/OpenFOAM-10은 OpenFOAM/OpenFOAM-10의 89f925dc708d068f84f51e8317e3bebcda64f5cb 기준이다. src/OpenFOAM-10/src/Allwmake에 이 프로젝트의 빌드 순서를 명시했다. 플랫폼, 사전, wmake, 라이브러리, 네 유틸리티의 원래 경로를 유지한다. 전체 패키지 설치가 필요 없지만 수치해석 구현은 OpenFOAM 기반이다.
* src/laser는 laserbeamfoam/LaserbeamFoam의 OpenFoam_Org_main, 38dd5fb967f1fd661dd914b45f6915d95c8a32e5의 laserHeatSource에서 분리했다. 원소 수송은 별도의 multiComponentlaserbeamFoam을 실행하지 않는다.
* src/solver는 사용자 MTCFD 소스다. 원저자 표기와 라이선스는 원본 헤더, src/OpenFOAM-10/COPYING, 최상위 LICENSE에 있다. [외부 소스 고지](#licenses)를 참고한다.
* 원본 응용 솔버들, 튜토리얼, 복사 모델 링크, VoFTurbulenceDamping, 이전 컴파일 산출물과 개발자 절대경로를 제외했다. fvModels와 fvConstraints가 직접 요구하는 열물성 및 압축성 운동량 라이브러리는 남겼다. 런타임 선택 모델까지 고려한 구성으로 모든 모델을 개별 파일 단위로 최소화한 것은 아니다.

### 어떤 코드를 수정할까

src/solver/MTCFD.C의 include는 대개 그 위치에서 실행되는 C++ 문장이다. 전역 API가 아니며 앞에서 만든 지역 변수와 객체를 공유한다. 변경 시 생성 순서와 변수 수명을 유지한다.

#### 초기화와 계산 순서

1. createFields.H에서 합금 설정과 TDB를 읽고 유동장과 상 물성을 만든다. 초기 열전도도와 비열을 계산한 뒤 레이저와 열유동장을 구성하고 전체 물성을 갱신한다. 마지막에 createSpeciesFields.H를 포함해 원소장을 생성하고 초기화 또는 재시작을 처리한다. 이 경로는 -postProcess에서도 사용한다.
2. updateProperties.H에는 updateThermalProperties와 updateProperties가 있다. 전자는 열전도도, 비열과 전기비저항을 갱신한다. 후자는 전체 물성 갱신 도중 전자를 호출한다. 두 초기 호출과 각 PIMPLE 반복의 호출 위치를 유지한다.
3. PIMPLE 반복에서는 VOF 직전의 gradAlpha를 보관한다. VOF 수송 후 활동도, 증발, 원소 수송 및 조성 집계, 물성 갱신, 용융풀 측정, 레이저 흡수, 운동량, 에너지, 압력 보정 순으로 계산한다.

| 단계 | 파일 | 읽고 쓰는 주요 값 |
|---|---|---|
| 장과 물성 생성 | createFields.H | T, U, p_rgh, 금속/기체 물성, 온도 함수 |
| 원소별 데이터 | createSpeciesFields.H | alphas, C, X, W, constant/alloyProperties의 물성, TDB 또는 기존 L 함수, 재시작 |
| 시간 및 계면 | readControls.H, moveMesh.H, alphaSuSp.H, rhofs.H | Courant 수, VOF/MULES, alphaPhi1, rhoPhi |
| TDB 입력 | src/thermodynamics/Tdb.H, Tdb.C, createFields.H | 온도 구간과 수식 항을 초기화 시 변환하고 activity.H에서 평가 |
| 열역학 | evaporation.H 내부의 activity.H와 증기 상태 계산 | 몰분율, 활동도, 증기압, Mach 수, Phi, Alpha |
| 증발 | evaporation.H | 반발압력 pVap, 냉각 Qv, 원소별 체적 환산 flux |
| 수송 | alphasEqn.H | 대류와 증발, 합 보정, 체적·몰·중량 기준 조성 |
| 물성 갱신 | updateProperties.H | 액상률, 비열, 열전도도, 비저항, 계면 법선 |
| 형상 관측 | meltPool.H | X 폭, +Y 깊이, +Z 주행. 금속/액상률 경계 0.5 |
| 광선 추적 | src/laser/laserHeatSource.C | 시간표, 광선 생성, 반사, 열원 deposition |
| 열유동 | UEqn.H → TEqn.H → pEqn.H | 가스·고상 감쇠, 마랑고니, 잠열, 온도/액상률, 압력 보정 |

수송 모델은 src/transportModels 아래 temperatureDependentViscosity와 incompressibleInterPhaseTransportModel에서 각각 빌드한다. 별도 로드가 필요한 라이브러리는 lib에 설치한다. make solver는 레이저와 수송 모델 라이브러리, 솔버를 차례로 빌드한다.

### 기존 버전과의 차이

- 레이저의 일반 입사 및 수직 입사 보정 경로 모두 absorptance 함수를 호출한다. n은 굴절률, k는 소광계수, s는 입사각의 사인이다. 사용자가 제공한 수정식은 d = sqrt((n² − k² − s²)² + 4 n² k²), alpha_laser = sqrt((d + n² − k² − s²)/2)이다. 원래 일반 입사 식에서는 마지막 항만 2로 나누었다. 결과 비교의 기준도 수정식을 적용한 원본이다.
- 증발 소스 계산에서 동일한 온도와 조성에 대한 지수와 분모 계산을 통합했다. 원소별 임시 전 영역 필드와 반복 디버그 통계, 갱신되지 않던 evap2/3 통계, 단계별 임시 시간 로그를 제거했다. 사용자가 보는 로그는 예전과 다르다.
- 금속 VOF와 원소 수송은 별도다. VOF 직전의 gradAlpha를 증발에 사용하고 원소 합을 VOF에 맞추는 순서를 보존했다. 따라서 전체 질량 보존이나 표면 후퇴를 별도로 검증해야 한다. 기존 total_evap 로그를 셀 체적 가중 CSV로 교체했다. src/analysis/StepCsv.H와 recordStep.H는 마지막 외부 반복의 결과를 시간 스텝당 한 번 기록한다. [데이터 정의](#analysis)를 참조한다.
- 형상 측정은 내부 면을 사용하므로 병렬 분할에 따라 측정값이 달라질 수 있다. 짧은 시동 테스트는 장시간 용융·증발과 물리적 타당성을 입증하지 않는다.

### 원소 수와 상 물성

createFields.H가 elements를 먼저 읽고 원소별 배열을 검증한다. Tdb.C는 같은 순서로 상호작용을 배치한다. 삼원계의 함수 네 개는 공통항과 세 원소 가중항을 뜻한다. activity.H의 작업 배열은 셀 반복문 밖에서 원소 수에 맞춰 할당한다.

내장 OpenFOAM의 twoPhaseMixture.C는 phases 항목이 있는 physicalProperties.metal을 우선 읽는다. phaseProperties는 새 기본 케이스에서 사용하지 않는다. 기존 OpenFOAM 사전 탐색은 다른 케이스를 위해 남겨 두었다.

alphasEqn.H의 조성 집계는 physicalProperties.metal에서 읽은 Tsolidus1.value()를 사용한다. 셀 온도가 금속 고상선보다 높은 경우에만 액상 조성을 집계하고 누적 최대 액상률을 갱신한다. 같은 온도는 제외한다. liquid 값은 updateProperties.H의 분말 마스크와 UEqn.H의 분말 유동 감쇠에도 연결된다.


### 이전 파일에서 옮긴 위치

| 이전 파일 | 현재 파일 |
|---|---|
| alloyData.H, materialInputs.H | src/solver/createFields.H |
| speciesFields.H, initComposition.H | src/solver/createSpeciesFields.H |
| updateKappaCp.H, updateProps.H | src/solver/updateProperties.H |
| vaporState.H, evaporationSources.H | src/solver/evaporation.H |
| compositionReport.H | src/solver/alphasEqn.H |
| solver/Tdb.C, solver/Tdb.H | src/thermodynamics/ |
| solver/temperatureDependentViscosity, solver/incompressibleInterPhaseTransportModel | src/transportModels/ |

<a id="analysis"></a>

## 스텝별 분석 데이터

계산 케이스의 `postProcessing/MTCFD.csv`에 실제 시간 스텝마다 한 행을 쓴다. MPI 전체 영역을 합산하고 master만 쓴다. 필드 출력 간격이나 PIMPLE 외부 반복 횟수와 독립적이다. `segment`는 실행 구간, `step`은 솔버의 시간 인덱스, `time_s`와 `dt_s`는 시간과 해당 스텝 길이다. 재시작할 때 기존 행을 보존하고 새 구간의 초기장부터 누적량을 다시 센다. 같은 케이스를 과거 시점에서 재실행하면 구간별로 구분해 분석한다. 열 구성이 달라지면 새 케이스를 사용한다.

### 실제 변화량과 증발 모델 비교

원소별 접두사(예: Zn_)와 전체 합계(total_)를 사용한다. 기준 질량은 각 셀의 **보정된 alphas.i × 원소 밀도 × 셀 체적**을 전체 영역에서 합한 값이다. 혼합물의 단일 금속 밀도로 환산한 질량과 다를 수 있다.

| 열 이름 | 의미 |
|---|---|
| initialMass_kg, mass_kg | 구간 시작 질량, 스텝 종료 후 질량 |
| massLoss_kg, massLossCum_kg | 직전 질량에서 현재 질량을 뺀 값, 초기 질량에서 현재 질량을 뺀 값 |
| outflow_kg | 같은 원소 수송식의 이산 대류 발산을 체적 적분하고 밀도와 dt를 곱한 순유출량. 유입이 크면 음수 |
| netLoss_kg, netLossCum_kg | 질량 감소에서 순유출을 뺀 영역 내부 순손실 및 누적값 |
| modelEvap_kg, modelEvapCum_kg | 원소 수송에 쓰는 증발 소스의 체적 적분에 원소 밀도와 dt를 곱한 예측 손실 및 누적값 |
| netLossRate_kg_s, modelEvapRate_kg_s | 해당 스텝 질량을 dt로 나눈 값 |
| netMinusModel_kg, netMinusModelCum_kg | 순손실에서 모델 예측을 뺀 차이 및 누적값 |
| correctionGain_kg | VOF 보정, 상하한 제한, 임계값 처리 후 질량에서 보정 직전 질량을 뺀 값 |
| transportResidual_kg | 직전 질량 − 보정 직전 질량 − 순유출 − 모델 예측 |

먼저 massLoss_kg와 netLoss_kg를 확인한다. 양수는 감소, 음수는 증가다. netLoss_kg에는 증발 외에도 VOF 보정 및 수치 오차가 들어간다. 이를 순수 증발량으로 해석하지 않는다. netMinusModel_kg = transportResidual_kg − correctionGain_kg다. 기본 Euler, 전역 시간 간격, 고정 격자를 기준으로 해석한다. 이동 격자, 국소 시간 적분, 다른 시간 차분법에서는 잔차에 추가 항이 포함될 수 있다. 반복이 여러 번이면 마지막 반복의 소스와 보정량을 한 번 반영한다.

### 조성과 열유동

- metal_wt_pct는 전체 영역의 원소별 질량비다. liquid_wt_pct는 스텝 종료 시 금속분율과 액상률이 compositionAlphaMin을 넘고 T > Tsolidus인 셀의 액상률 가중 질량비다. melted_wt_pct는 저장된 최대 액상률과 현재 액상률 중 큰 값으로 가중한다. resolidified_wt_pct는 그 최대값과 현재 액상률 차이로 가중한다. 공간상의 용융 이력이며 이동하는 입자의 추적 결과는 아니다.
- Tmax_K, Tavg_K, Tmetal_K, Tliquid_K는 최고 온도와 영역별 체적 가중 평균이다. Umax_m_s, Uavg_m_s는 속력, pVapMax_Pa, pVapAvg_Pa는 반발압력이다. 열전도도, 비열, 비저항은 마지막 물성 갱신값의 체적 평균이다.
- laserPower_W는 레이저 입력의 합, laser0 좌표는 첫 레이저의 진동 포함 위치다. absorbedPower_W는 열원 체적 적분, absorptivity_pct는 총 입력 대비 비율이다. evapCooling_W는 에너지 방정식의 Qv × |gradAlpha| × thermalDamper 적분이다. absorbedEnergy_J와 evapCoolingCum_J는 실제 dt를 곱해 누적한다. latentEnergy_J는 rho × LatentHeat × epsilon1의 체적 적분이다. 경계 열유속까지 포함한 완전한 에너지 수지는 아니다.
- liquidVolume_m3와 meltedVolume_m3는 스텝 종료 시 액상률 및 최대 액상률에 금속분율과 셀 체적을 곱한 합이다. 형상은 기존 meltPool.H의 에너지 방정식 풀이 직전 값을 사용한다. 길이 단위는 m다. 형상은 내부 면 교차에 의존하며 분할에 따라 달라질 수 있다. keyholeInterfaceDetected는 금속 계면 검출 여부이고 물리적인 키홀 형성을 확정하지 않는다.
- 미검출 형상과 분모가 0인 비율은 빈칸으로 둔다. 원소별 열은 elements 순서대로 생성한다. 기본 네 원소에서 총 139열이다.

소스 디렉터리에서 `python3 scripts/tests/check_csv.py /path/to/case/postProcessing/MTCFD.csv`로 열 구성과 질량 회계를 확인한다.

<a id="validation"></a>

## 검증 기록

Ubuntu 22.04.5 LTS on WSL2, Intel Core i9-10940X, Open MPI 4.1.2, double precision, 32-bit label. 단일 호스트에서 10개 MPI 프로세스를 코어별로 바인딩했다. 별도 작업 트리에서 소스부터 빌드했다. 기존 시스템의 OpenFOAM과 사용자 라이브러리를 링크하지 않았으며 make audit으로 ldd 경로를 확인했다. OpenFOAM이 전혀 없는 새 OS에서 설치한 시험까지 수행하지는 않았다.

### 비교 기준

사용자 MTCFD 원본 C++와 OpenFoam_Org_main 원본에 요청받은 alpha_laser 괄호 수정과 활성화 메시지를 적용해 별도 referenceFoam을 빌드했다. 두 버전은 같은 프로젝트 안에서 직접 컴파일한 OpenFOAM 10 기반 라이브러리를 사용하며, 레이저와 점도 및 상간 모델 라이브러리는 각각 별도 경로에서 로드했다. 수정 전의 잘못된 광학식을 기준으로 삼지 않았다.

### 결과

| 케이스 | 시간 스텝 | 마지막 최고 온도 | 마지막 흡수 출력 | 솔버 경과 시간 | 최종 파일 일치 |
|---|---:|---:|---:|---:|---:|
| 원본 격자 설정, 초기 300 K | 3 | 662.4265216 K | 55.51545455 W | 35 s | 380/380 |
| 빠른 격자 병합 적용, 초기 300 K | 3 | 662.4265216 K | 55.51545455 W | 34 s | 380/380 |
| 증발 계산 확인, 초기 1800 K | 1 | 2219.317278 K | 105.3167037 W | 21 s | 380/380 |

각 행은 2,592,000셀, 고정 Δt = 1e-7 s로 실행했다. Scotch로 분할한 각 영역의 최종 시간 디렉터리 내 일반 필드 파일 38개를 SHA-256으로 비교했다. uniform 하위 폴더와 광선 VTK 및 텍스트 로그는 해시 비교에서 제외했다. 시간별 레이저 흡수 출력도 비교했다. 시간은 격자 생성 및 분할을 제외한 솔버 로그 기준이며 속도 향상의 통계적 근거로 사용하지 않는다.

최대 분할 영역은 261,133셀이다. 기본 테스트의 처음 두 스텝 흡수 출력은 55.47402303 W, 55.48663736 W였다. 고온 검증은 별도 복사본의 T 내부장을 1800 K로 바꾼 진단용 시험이다. 네 원소의 증발 진단값이 모두 0보다 크고 최대 반발압력은 68,358.56815 Pa였다. 고온 초기값은 배포용 case에 반영하지 않았다.

### 해석 범위

본 계산의 종료 시간 0.0032 s까지 장시간 해석한 결과는 아니다. 기본 검증은 0.0000003 s까지다. 기본 3스텝에서 alpha.metal 최솟값은 약 −1.08e−7로 작은 음의 오차가 관찰됐다. 원본과 동일하게 유지했다. 장기 질량 보존과 수렴성은 후속 검증이 필요하다.

동일한 분할과 시간, 바이너리 출력 설정으로 얻은 폴더 두 개가 있으면 python3 scripts/compare.py 폴더A 폴더B로 비교할 수 있다. 하드웨어, 분할, 컴파일러가 달라진 결과에는 수치 허용오차 기반 비교가 추가로 필요하다.

### alloyProperties 외부 입력 검증

make solver 및 라이브러리 검사 후 기존 hot의 0 시점과 분할 격자를 임시 복사해 1800 K, 10개 MPI 프로세스, 1스텝으로 계산했다. scripts/compare.py로 기존 hot과 비교했다.

- 기본 입력에서 최종 필드 380개가 모두 일치했다. 레이저 흡수 출력은 105.3167037 W였다.
- MgZn L0의 (-95 1 1)을 (-171000 0 1)로 바꿔도 380개가 모두 일치했다. 이 두 항은 초기 온도 1800 K에서만 동등하므로 일반적인 대체식으로 쓰면 안 된다.
- 같은 실행 파일에서 (-170000 0 1)로 변경하면 Mg의 total evap 진단값은 6.89637483에서 7.071841569로, Zn은 10.03423744에서 10.32220948로 변했다. 이는 입력 반영 확인용이며 총 증발 질량을 의미하지 않는다.

### TDB 입력 및 기존 형식 호환성

기존 hot의 초기장과 분할 격자 복사본에서 1800 K, MPI 10개, 1스텝을 실행했다. 기본 AlCuMgZn.tdb와 이전 binary/ternary 입력을 각각 scripts/compare.py로 hot과 대조했다. 두 실행 모두 필드 380개가 바이트 단위로 일치하고 레이저 흡수 출력은 105.3167037 W였다. 이 검사는 장시간 거동이나 온도 구간 전체의 물성 정확도를 보증하지 않는다.

make test-tdb로 로그와 거듭제곱, 구간 경계, 이원계 역순 5차 항, 삼원계 공통항과 원소 순서, 구문 오류 및 중복 입력을 검사한다.

### 원소 수 변경 및 상 물성 통합

phaseProperties 없이 기본 4원계로 기존 hot의 1800 K 초기장과 분할 격자에서 10개 MPI 프로세스, 1스텝을 실행했다. scripts/compare.py 결과 380개 필드 파일이 일치했고 흡수 출력은 105.3167037 W였다.

동일한 실행 파일로 별도 입력에서 Zn Al 순서의 2원계 및 Al Cu Mg Zn Si 5원계를 실행했다. 각 프로세스의 alphas 필드 집합을 확인했다. 추가 원소 Si에는 테스트용 임시 물성과 상호작용을 사용했다. 두 계산은 가변 원소 수와 필드 생성 검사이며 해당 합금의 물성이나 물리적 타당성을 검증하지 않았다.

### 조성 집계 고상선 경계 검사

임시 축소 격자의 초기장을 T = 802 K, alpha.metal = 0.9로 설정한 뒤 같은 솔버로 각 1스텝 실행했다. 금속 Tsolidus가 805 K 및 802 K일 때 liquid vol과 melted vol은 모두 0이고 800 K일 때 두 합계가 모두 양수였다. 기본 케이스의 Tsolidus는 805 K로 유지했다.

### 솔버 파일 통합 전후 비교

Tsolidus 연동을 적용한 후 파일 통합 직전의 실행 파일과 사용자 라이브러리를 별도로 보관해 기준 계산을 새로 실행했다. 같은 분할 격자, 초기장, 물성, TDB, 수치 설정으로 최종 빌드를 실행했다. 두 케이스 모두 2,592,000셀, MPI 10개, 고정 시간 간격 1e-7 s를 사용했다.

| 초기 온도 | 스텝 수 | 시간별 흡수 출력 (W) | 최종 필드 일치 | 광선 VTK 및 uniform/time 일치 |
|---|---:|---|---:|---:|
| 300 K | 3 | 55.47402303, 55.48663736, 55.51545455 | 380/380 | 11/11 |
| 1800 K | 1 | 105.3167037 | 380/380 | 11/11 |

scripts/compare.py로 각 프로세스의 마지막 출력 필드 38개를 SHA-256으로 대조했다. 케이스별 광선 VTK 1개와 uniform/time 10개를 별도로 대조했다. 온도, 증발, 조성, 압력 보정 등 수치 로그도 비교했다. 실행 경로와 소요 시간은 비교에서 제외했다. 이 결과는 위 두 단기 시험에 한정된다.

### 스텝별 CSV와 로그 변경 검증

변경 직전 실행 파일과 라이브러리로 비교 기준을 다시 계산했다. 10개 MPI 프로세스, 2,592,000셀에서 300 K 3스텝과 1800 K 1스텝의 최종 필드가 각각 380/380 일치했다. 흡수 출력은 기존 로그의 유효숫자 10자리에서 일치했다. 새 출력은 postProcessing/MTCFD.csv이며 기존 total_evap과 조성 진단 로그를 대체한다.

네 원소에서 139열을 확인했다. 축소 격자에서 PIMPLE 외부 반복 2회로 2스텝 실행하고 1스텝 재시작했을 때 헤더 1개와 데이터 3행이 기록됐다. scripts/tests/check_csv.py로 세 케이스 모두 원소 질량 합계, 스텝 손실 및 누적 관계를 확인했다.

1800 K 진단 시험 1스텝에서 전체 원소장 감소량은 17.6154 ng, 대류 순유출은 0 ng, 증발 소스 예측은 34.5844 ng, 보정으로 인한 증가는 16.9690 ng이었다. 이 짧은 시험은 기록 방식의 확인용이다. 활발한 증발이 지속되는 구간의 물리적 정확도는 별도 검증이 필요하다.

<a id="licenses"></a>

## 라이선스와 외부 소스

### OpenFOAM 10

`src/OpenFOAM-10/`은 [OpenFOAM Foundation의 OpenFOAM 10](https://github.com/OpenFOAM/OpenFOAM-10/tree/89f925dc708d068f84f51e8317e3bebcda64f5cb)에서 필요한 소스와 빌드 도구를 선별한 것이다. MTCFD 빌드 순서와 상 물성 입력 처리를 수정했다. 원본 고지는 [COPYING](src/OpenFOAM-10/COPYING) 및 각 소스 헤더에 있다.

### LaserbeamFoam

`src/laser/`는 [LaserbeamFoam의 laserHeatSource](https://github.com/laserbeamfoam/LaserbeamFoam/tree/38dd5fb967f1fd661dd914b45f6915d95c8a32e5)에서 분리했다. MTCFD에서 흡수율 식의 괄호 및 진단 출력을 수정했다. 배포본에 포함된 GNU GPL v3 전문은 [LICENSE](LICENSE)에 보존했다. solids4foam 등 개별 파일의 원저자 및 라이선스 고지도 각 소스 헤더에 유지했다.
