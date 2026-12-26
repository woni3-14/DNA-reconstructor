# DNA Reconstructor

알고리즘 수업 기말 프로젝트. 합성 DNA 서열에서 뽑은 짧은 read를 reference에 맵핑하고, 위치별 염기 투표로 원본 서열을 추정한다.

- **Naive**는 read마다 reference의 모든 시작 위치를 검사한다. [소스 코드](project/practice/reconstruct_naive.cpp)
- **Index**는 K-mer 해시 인덱스로 시작 후보를 찾고, 그 후보에서 read 전체의 mismatch를 검사한다. [소스 코드](project/reconstructive_index.cpp)

## 빌드와 실행

저장소 루트에서 실행한다. 입력 순서는 `N L C D`이며, 각각 원본 서열 길이, read 길이, 목표 평균 커버리지, read당 허용 mismatch 수다.

```bash
g++ -std=c++11 -O2 project/practice/reconstruct_naive.cpp -o reconstruct_naive
g++ -std=c++11 -O2 project/reconstructive_index.cpp -o reconstructive_index

printf '3000 30 6 5\n' | ./reconstruct_naive
printf '3000 30 6 5\n' | ./reconstructive_index
```

두 버전은 같은 고정 seed로 데이터를 만들고, reference의 변이율을 **0%, 1%, 10%, 20%, 30%**로 바꿔 실험한다. 실행한 폴더에 요약 파일 `summary_result.txt`, `index_summary_result.txt`와 변이율별 상세 맵핑 파일이 저장된다.
