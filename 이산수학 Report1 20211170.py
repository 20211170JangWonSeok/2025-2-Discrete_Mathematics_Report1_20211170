import copy  # 행렬 복사를 위해 copy 모듈 사용


# 1. 행렬 입력 함수

def input_matrix():
    print(">> [1단계] 행렬 입력 기능 실행 중... \n")
    
    n = int(input("정방행렬의 크기 n을 입력하세요: "))  # 행렬의 크기 n 입력
    
    matrix = []  # 빈 리스트 생성 (2차원 행렬 저장용)
    print(f"{n}x{n} 행렬의 원소를 한 줄씩 입력하세요.") 
    
    for i in range(n):  # n번 반복하여 각 행 입력
        row = list(map(float, input().split()))  # 한 줄 입력받아 실수 리스트로 변환
        if len(row) != n:  # 입력한 원소 개수가 n과 다르면 오류
            raise ValueError("입력한 행의 원소 개수가 잘못되었습니다.")
        matrix.append(row)  # 행렬에 행 추가
        
    print("-"*50, "\n")
        
    return matrix  # 완성된 행렬 반환


# 2. 행렬식 (det) 계산 (재귀)

def determinant(matrix):
    n = len(matrix)  # 행렬의 크기
    
    if n == 1:  # 1x1 행렬인 경우
        return matrix[0][0]
    
    if n == 2:  # 2x2 행렬인 경우
        return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]

    det = 0  # 행렬식 값 초기화
    for c in range(n):  # 첫 번째 행 기준으로 전개
        # 소행렬 생성 (해당 열 제외)
        minor = [row[:c] + row[c+1:] for row in matrix[1:]]
        # 여인수 전개 ((-1)^(행+열) * 원소 * 소행렬식)
        det += ((-1) ** c) * matrix[0][c] * determinant(minor)
        
    return det  # 행렬식 반환


# 3. 행렬식 방식 역행렬

def inverse_by_adjugate(matrix):
    n = len(matrix)  # 행렬 크기
    det = determinant(matrix)  # 행렬식 계산
    
    if det == 0:  # 행렬식이 0이면 역행렬 없음
        raise ValueError("역행렬이 존재하지 않습니다. (행렬식 det = 0)")

    cofactors = []  # 여인수 행렬 저장
    
    for r in range(n):  # 각 행
        cofactor_row = []  # 여인수 한 행 저장
        for c in range(n):  # 각 열
            # 소행렬 생성 (r행, c열 제외)
            minor = [row[:c] + row[c+1:] for i, row in enumerate(matrix) if i != r]
            # 여인수 계산
            cofactor = ((-1) ** (r + c)) * determinant(minor)
            cofactor_row.append(cofactor)  # 여인수 추가
        cofactors.append(cofactor_row)  # 한 행 추가

    # 수반행렬: 여인수 행렬의 전치
    cofactors = list(map(list, zip(*cofactors)))
    # (1/det) * 수반행렬 = 역행렬
    inverse = [[cofactors[r][c] / det for c in range(n)] for r in range(n)]
    
    return inverse


# 4. 가우스-조던 방식 역행렬

def inverse_by_gauss_jordan(matrix):
    n = len(matrix)  # 행렬 크기
    # 행렬과 단위행렬을 합쳐 확장 행렬 생성
    augmented = [row + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(copy.deepcopy(matrix))]

    # 가우스-조던 소거 과정
    for i in range(n):  # 각 행에 대해 반복
        if augmented[i][i] == 0:  # 피벗이 0이면 아래 행과 교환
            for j in range(i+1, n):
                if augmented[j][i] != 0:
                    augmented[i], augmented[j] = augmented[j], augmented[i]
                    break
            else:  # 모두 0이면 역행렬 없음
                raise ValueError("역행렬이 존재하지 않습니다. (가우스-조던 소거법 실패)")

        pivot = augmented[i][i]  # 현재 피벗 값
        # 피벗을 1로 만들기 위해 행 전체를 pivot으로 나눔
        augmented[i] = [x / pivot for x in augmented[i]]

        # 다른 행들의 피벗 열을 0으로 만듦
        for j in range(n):
            if i != j:
                factor = augmented[j][i]  # 제거할 계수
                augmented[j] = [augmented[j][k] - factor * augmented[i][k] for k in range(2*n)]

    inverse = [row[n:] for row in augmented]  # 오른쪽 절반이 역행렬
    
    return inverse


# 5. 검산 기능 (행렬 곱 & 항등행렬 판정)

def multiply_matrices(A, B):
    n = len(A)  # 행렬 크기
    result = [[0]*n for _ in range(n)]  # 결과 행렬 초기화
    
    for i in range(n):  # 행
        for j in range(n):  # 열
            for k in range(n):  # 곱셈 수행
                result[i][j] += A[i][k] * B[k][j]
                
    return result

def is_identity(matrix, tol=1e-6):
    n = len(matrix)  # 행렬 크기
    
    for i in range(n):
        for j in range(n):
            if i == j:  # 대각 원소는 1이어야 함
                if abs(matrix[i][j] - 1) > tol:
                    return False  # 항등행렬이 아니면 False
            else:  # 비대각 원소는 0이어야 함
                if abs(matrix[i][j]) > tol:
                    return False  # 항등행렬이 아니면 False
                
    return True  # 항등행렬이면 True


# 6. 행렬 출력 함수

def matrixout(mx, size):
    for i in range(size):               # 각 행 출력
        for j in range(size):           # 각 열 순회
            val = mx[i][j]
            if abs(val) < 1e-10:   # 너무 작은 값은 0으로 처리
                val = 0.0
            print("%7.3f" % val, end=" ")  # 숫자 포맷 (폭 7, 소수점 3자리)
        print()  # 행 끝에서 줄바꿈

    print()        


# 7. 메인 함수

def main():
    try:
        print()
        print(">> Report1: 역행렬을 구하는 프로그램 작성하기 \n")
        print("-"*50, "\n")
        
        A = input_matrix()  # 행렬 입력

        inv1 = None  # 행렬식 방식 결과 초기화
        inv2 = None  # 가우스-조던 방식 결과 초기화

        # (1) 행렬식 방식 역행렬 계산 및 출력
        print(">> [2단계] 수반행렬(행렬식) 방식으로 역행렬 계산 중... \n")
        print("행렬식/수반행렬을 이용한 역행렬:")
        
        try:
            inv1 = inverse_by_adjugate(A)  # 역행렬 계산
            matrixout(inv1, len(inv1))
            # 검산
            print("검산 (A * A^-1):")
            check1 = multiply_matrices(A, inv1)
            matrixout(check1, len(check1))
            print("검산 결과:", "성공 (항등행렬)" if is_identity(check1) else "실패")
        except Exception as e:
            print("행렬식 방식 실패:", e)
            
        print("-"*50, "\n")

        # (2) 가우스-조던 방식 역행렬 계산 및 출력
        print(">> [3단계] 가우스-조던 소거법으로 역행렬 계산 중... \n")
        print("가우스-조던 소거법을 이용한 역행렬:")
        
        try:
            inv2 = inverse_by_gauss_jordan(A)
            matrixout(inv2, len(inv2))
            # 검산
            print("검산 (A * A^-1):")
            check2 = multiply_matrices(A, inv2)
            matrixout(check2, len(check2))
            print("검산 결과:", "성공 (항등행렬)" if is_identity(check2) else "실패")
        except Exception as e:
            print("가우스-조던 방식 실패:", e)
            
        print("-"*50, "\n")

        # (3) 두 결과 비교
        print(">> [4단계] 결과 출력 및 비교 실행 \n")
        
        if inv1 is not None and inv2 is not None:
            same = all(all(abs(inv1[i][j] - inv2[i][j]) < 1e-6 for j in range(len(A))) for i in range(len(A)))
            if same:
                print("두 방법의 결과가 동일합니다.")
            else:
                print("두 방법의 결과가 다릅니다.")
        else:
            print("이 행렬은 역행렬이 존재하지 않습니다.")

    except Exception as e:  # 오류 처리
        print("오류:", e)


# 8. 실행 시작

if __name__ == "__main__":
    main()  # 메인 함수 실행
