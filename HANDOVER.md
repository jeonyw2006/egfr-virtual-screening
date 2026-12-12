# Solar Pro 4 에 넘기는 방법

## 1. 무엇을 넘기나

`egfr-vs/` 폴더 전체를 넘긴다. 핵심은 세 폴더다.

```
egfr-vs/
├── experiment/     계산 결과 (Solar Pro 4 가 읽는다)
├── skill/          작성 지침 (Solar Pro 4 가 따른다)
└── report/         결과물이 생길 자리 (지금은 비어 있음)
```

`tools/`, `.venv*/` 는 넘기지 않아도 된다. 용량만 크고 보고서 작성에 쓰이지 않는다.

## 2. 넘길 프롬프트

Solar Pro 4 에게 아래를 그대로 준다.

```
skill/screening-report/SKILL.md 를 읽고, 그 지침에 따라 report/final.docx 를 작성하라.

- 저장소 루트에서 작업한다.
- SKILL.md 2절의 검산을 먼저 수행하고, 통과한 경우에만 보고서를 쓴다.
- SKILL.md 1절의 파일 중 하나라도 없으면 중단하고 어떤 파일이 없는지 보고한다.
- 모든 숫자는 experiment/ 의 결과 파일에서 읽은 값만 쓴다.
```

## 3. 실행 환경 요건

Solar Pro 4 가 **파일을 읽고 파이썬을 실행할 수 있는 환경**이어야 한다.
채팅창에 텍스트만 붙여넣는 방식으로는 되지 않는다. 이유는 아래 표에 있다.

| 파일 | 크기 | 비고 |
|---|---|---|
| `experiment/counts.csv` | 1 KB 미만 | 그대로 읽어도 된다 |
| `experiment/docking.csv` | 0.2 MB | 그대로 읽어도 된다 |
| `experiment/solubility.csv` | 93 MB | **pandas 로 집계만** 하라 |
| `experiment/audit.csv` | 518 MB | **pandas 로 집계만** 하라 |

필요한 파이썬 패키지는 세 개다.

```
pandas
python-docx
pillow        # 그림 삽입 시 필요
```

이 저장소의 `.venv` 에는 이미 모두 설치되어 있다.

```powershell
.venv\Scripts\python.exe -c "import pandas, docx; print('OK')"
```

## 4. 검산을 먼저 돌려 보려면

보고서 작성 전에 SKILL.md 2절의 검산만 따로 확인할 수 있다.

```powershell
.venv\Scripts\python.exe experiment\code\s24_verify_skill.py
```

현재 상태에서는 6개 검사가 모두 PASS 한다. 종료 코드가 0 이면 진행해도 된다.

## 5. 넘기기 전 확인 사항

- [ ] `experiment/counts.csv` 가 8단계를 담고 있는가
- [ ] `experiment/audit.csv`, `solubility.csv`, `docking.csv` 가 있는가
- [ ] `experiment/figures/` 에 PNG 13개와 `figures_index.csv` 가 있는가
- [ ] `skill/screening-report/SKILL.md` 가 있는가
- [ ] `report/` 폴더가 존재하는가 (비어 있어도 된다)
- [ ] `s24_verify_skill.py` 가 종료 코드 0 으로 끝나는가

## 6. 결과물이 마음에 들지 않으면

보고서 파일을 직접 고치지 않는다. **`skill/screening-report/SKILL.md` 를 고친 뒤
다시 생성**한다. 과제 채점 기준이 "사람이 보고서 글을 직접 수정하는 것이 아니라
스킬 내 프롬프트를 다듬어 보고서를 수정"하는 것이기 때문이다.

자주 쓰게 될 수정 지점은 다음과 같다.

| 고치고 싶은 것 | SKILL.md 에서 고칠 곳 |
|---|---|
| 글이 너무 길다 | 4절 분량 상한, 5절 작성 규칙 |
| 문체가 어색하다 | 5절 작성 규칙 |
| 그림이 적다 / 많다 | 6절 그림 지침 |
| 표가 부족하다 | 6절 표 지침 |
| 한계 서술이 약하다 | 4절 한계 목록 |
