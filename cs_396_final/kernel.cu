#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <chrono>
#include <fstream>
#include <cuda_runtime.h>

// Constant Incremental Gap Penalty
constexpr int W = 2;

// Similarity Score
__host__ __device__ inline int S(char a, char b) {
	return (a == b) ? 3 : -3;
}

// Computes every cell on anti-diagonal d (where i + j == d).
// H is a flat row-major array: H[i][j] -> H[i * cols + j]
__global__ void fillDiagonal(int* H, const char* s1, const char* s2,
	int d, int iStart, int count, int cols) {
	int t = blockIdx.x * blockDim.x + threadIdx.x;
	if (t >= count) return;

	int i = iStart + t;
	int j = d - i;

	int diag = H[(i - 1) * cols + (j - 1)] + S(s1[i - 1], s2[j - 1]);
	int up = H[(i - 1) * cols + j] - W;
	int left = H[i * cols + (j - 1)] - W;

	H[i * cols + j] = max(max(diag, up), max(left, 0));
}

std::string SmithWaterman(std::vector<char>& Sq1, std::vector<char>& Sq2) {
	int n = Sq1.size();
	int m = Sq2.size();
	int cols = m + 1;
	size_t total = (size_t)(n + 1) * cols;

	// allocate device memory and copy the sequences over
	int* d_H;
	char* d_s1;
	char* d_s2;
	cudaMalloc(&d_H, total * sizeof(int));
	cudaMalloc(&d_s1, n);
	cudaMalloc(&d_s2, m);
	cudaMemset(d_H, 0, total * sizeof(int));
	cudaMemcpy(d_s1, Sq1.data(), n, cudaMemcpyHostToDevice);
	cudaMemcpy(d_s2, Sq2.data(), m, cudaMemcpyHostToDevice);

	// fill the scoring matrix one anti-diagonal at a time
	const int threads = 256;
	for (int d = 2; d <= n + m; d++) {
		int iStart = std::max(1, d - m);
		int iEnd = std::min(n, d - 1);
		int count = iEnd - iStart + 1;
		int blocks = (count + threads - 1) / threads;
		fillDiagonal << <blocks, threads >> > (d_H, d_s1, d_s2, d, iStart, count, cols);
	}

	// copy the matrix back for the traceback
	std::vector<int> H(total);
	cudaMemcpy(H.data(), d_H, total * sizeof(int), cudaMemcpyDeviceToHost);

	int Largest = 0, i = 0, j = 0;
	for (int x = 1; x <= n; x++) {
		for (int y = 1; y <= m; y++) {
			if (H[x * cols + y] > Largest) {
				Largest = H[x * cols + y];
				i = x;
				j = y;
			}
		}
	}

	cudaFree(d_H);
	cudaFree(d_s1);
	cudaFree(d_s2);

	// traceback
	std::string align1, align2;
	while (i > 0 && j > 0 && H[i * cols + j] > 0) {
		int cur = H[i * cols + j];
		int scoreDiag = H[(i - 1) * cols + (j - 1)] + S(Sq1[i - 1], Sq2[j - 1]);
		int scoreLeft = H[i * cols + (j - 1)] - W;

		if (cur == scoreDiag) {
			// both sequences advance
			align1 += Sq1[i - 1];
			align2 += Sq2[j - 1];
			i--;
			j--;
		}
		else if (cur == scoreLeft) {
			// gap in Sq1
			align1 += '-';
			align2 += Sq2[j - 1];
			j--;
		}
		else {
			// gap in Sq2
			align1 += Sq1[i - 1];
			align2 += '-';
			i--;
		}
	}

	std::reverse(align1.begin(), align1.end());
	std::reverse(align2.begin(), align2.end());

	return align1 + "\n" + align2;
}

// Reads a sequence from a text file, skipping whitespace and FASTA header lines
std::vector<char> loadSequence(const std::string& filename) {
	std::ifstream file(filename);
	if (!file) {
		std::cerr << "Could not open " << filename << std::endl;
		exit(1);
	}

	std::vector<char> seq;
	std::string line;
	while (std::getline(file, line)) {
		for (char c : line) {
			if (std::isalpha((unsigned char)c)) {
				seq.push_back(std::toupper((unsigned char)c));
			}
		}
	}
	return seq;
}

int main() {

	std::vector<char> Sq1 = loadSequence("Covid_RNA_Sequence_2019.txt");
	std::vector<char> Sq2 = loadSequence("Covid_RNA_Sequence_2026.txt");
	std::cout << "Loaded " << Sq1.size() << " and " << Sq2.size() << " bases" << std::endl;

	cudaFree(0);   // forces CUDA to initialize before timing starts

	auto start = std::chrono::high_resolution_clock::now();
	std::string result = SmithWaterman(Sq1, Sq2);
	auto end = std::chrono::high_resolution_clock::now();

	std::chrono::duration<double, std::milli> elapsed = end - start;

	std::cout << "Alignment:\n" << result << std::endl;
	std::cout << "Time: " << elapsed.count() << " ms" << std::endl;

	return 0;
}