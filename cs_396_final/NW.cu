
//libraries
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "Needleman_Wunsch.h"
#include "Smith_Waterman.h"

#include <stdio.h>
#include <vector>
#include <random>
#include <iostream>
#include <chrono>
#include <cmath>

#define TILE_SIZE 8

//Global Sequence Alignment, tiles divide matrix into diagonals
//one block calculates one tile
//each thread in a block calculates one row of the tile
__global__ void find_path(int* ScoringMatrix, char* DirectionArray, char* d_SequenceA, char* d_SequenceB, int ASize, int BSize, int FirstRowInCurrentDiagonal, int CurrentDiagonal)
{
	int BlockRow = FirstRowInCurrentDiagonal + blockIdx.x;
	int BlockColumn = CurrentDiagonal - BlockRow;
	int ScoringMatrixRow = BlockRow * TILE_SIZE + threadIdx.x + 1;

	for (int i = 0; i < 2 * TILE_SIZE; i++)
	{
		int TurnClock = i - threadIdx.x;
		int ScoringMatrixColumn = BlockColumn * TILE_SIZE + TurnClock + 1;

		if (TurnClock >= 0 && TurnClock < TILE_SIZE && ScoringMatrixColumn <= ASize && ScoringMatrixRow <= BSize)

		{
			int gID = ScoringMatrixRow * (ASize + 1) + ScoringMatrixColumn;
			int matching_characters = (d_SequenceA[ScoringMatrixColumn - 1] == d_SequenceB[ScoringMatrixRow - 1]) ? 1 : -1;
			
			int left = ScoringMatrix[gID - 1] - 1;
			int up = ScoringMatrix[gID - (ASize + 1)] - 1;
			int diagonal = ScoringMatrix[gID - (ASize + 2)] + matching_characters;

			if (max(left, max(up, diagonal)) == left)
			{
				ScoringMatrix[gID] = left;
				DirectionArray[gID] = 'l';
			}

			else if (max(left, max(up, diagonal)) == up)
			{
				ScoringMatrix[gID] = up;
				DirectionArray[gID] = 'u';

			}

			else if (max(left, max(up, diagonal)) == diagonal)
			{
				ScoringMatrix[gID] = diagonal;
				DirectionArray[gID] = 'd';
			}
		}

		__syncthreads();
	}
}

// Similarity Score - Smith-Waterman
__host__ __device__ inline int S_GPU(char a, char b) {
	return (a == b) ? 3 : -3;
}

__global__ void fillDiagonal(int* H, const char* s1, const char* s2,
	int d, int iStart, int count, int cols) {
	int t = blockIdx.x * blockDim.x + threadIdx.x;
	if (t >= count) return;

	int i = iStart + t;
	int j = d - i;

	int diag = H[(i - 1) * cols + (j - 1)] + S_GPU(s1[i - 1], s2[j - 1]);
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

	std::cout << "Similarity Score: " << Largest << std::endl;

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

		if (!line.empty() && line[0] == '>')
		{
			continue;
		}
		
		for (char c : line) {
			if (std::isalpha((unsigned char)c)) {
				seq.push_back(std::toupper((unsigned char)c));
			}
		}
	}
	return seq;
}

//main function for executing sequence alignments
int main()
{
	//character variable to exit loop
	char exit = '\0';
	
	//keep running tests until user is done
	while (exit != 'n')
	{
		//variable for storing which alignment to run
		int TestToRun = -1;

		//variables for storing which sequences to use in alignment
		int SequenceToRun1 = -1;
		int SequenceToRun2 = -1;

		//variables for storing corresponding file names
		std::string FileNameA, FileNameB;

		//prompt user 
		std::cout << "Please Select which sequence alignment you would like to run: " << std::endl;
		std::cout << "1 - Global Sequence Alignment (SEQUENTIAL)" << std::endl;
		std::cout << "2 - Global Sequence Alignment (PARALLEL)" << std::endl;
		std::cout << "3 - Local Sequence Alignment	(SEQUENTIAL)" << std::endl;
		std::cout << "4 - Local Sequence Alignment (PARALLEL)" << std::endl;

		std::cin >> TestToRun;

		std::cout << "Please select which sequence you would like to run the alignment on: " << std::endl;
		std::cout << "1 - COVID_19_2019" << std::endl;
		std::cout << "2 - COVID_19_2020" << std::endl;
		std::cout << "3 - COVID_19_2021" << std::endl;
		std::cout << "4 - COVID_19_2022" << std::endl;
		std::cout << "5 - COVID_19_2023" << std::endl;
		std::cout << "6 - COVID_19_2024" << std::endl;
		std::cout << "7 - COVID_19_2025" << std::endl;
		std::cout << "8 - COVID_19_2026" << std::endl;

		std::cin >> SequenceToRun1;

		switch (SequenceToRun1)
		{
		case 1:
			FileNameA = "Covid_RNA_Sequence_2019.txt";
			break;

		case 2:
			FileNameA = "Covid_RNA_Sequence_2020.txt";
			break;

		case 3:
			FileNameA = "Covid_RNA_Sequence_2021.txt";
			break;

		case 4:
			FileNameA = "Covid_RNA_Sequence_2022.txt";
			break;

		case 5:
			FileNameA = "Covid_RNA_Sequence_2023.txt";
			break;

		case 6:
			FileNameA = "Covid_RNA_Sequence_2024.txt";
			break;

		case 7:
			FileNameA = "Covid_RNA_Sequence_2025.txt";
			break;

		case 8:
			FileNameA = "Covid_RNA_Sequence_2026.txt";
			break;
		}

		std::cout << "Please select another sequence you would like to run the alignment on: " << std::endl;
		std::cout << "1 - COVID_19_2019" << std::endl;
		std::cout << "2 - COVID_19_2020" << std::endl;
		std::cout << "3 - COVID_19_2021" << std::endl;
		std::cout << "4 - COVID_19_2022" << std::endl;
		std::cout << "5 - COVID_19_2023" << std::endl;
		std::cout << "6 - COVID_19_2024" << std::endl;
		std::cout << "7 - COVID_19_2025" << std::endl;
		std::cout << "8 - COVID_19_2026" << std::endl;

		std::cin >> SequenceToRun2;

		switch (SequenceToRun2)
		{
		case 1:
			FileNameB = "Covid_RNA_Sequence_2019.txt";
			break;

		case 2:
			FileNameB = "Covid_RNA_Sequence_2020.txt";
			break;

		case 3:
			FileNameB = "Covid_RNA_Sequence_2021.txt";
			break;

		case 4:
			FileNameB = "Covid_RNA_Sequence_2022.txt";
			break;

		case 5:
			FileNameB = "Covid_RNA_Sequence_2023.txt";
			break;

		case 6:
			FileNameB = "Covid_RNA_Sequence_2024.txt";
			break;

		case 7:
			FileNameB = "Covid_RNA_Sequence_2025.txt";
			break;

		case 8:
			FileNameB = "Covid_RNA_Sequence_2026.txt";
			break;
		}

		if (TestToRun == 1)
		{
			CPU_Sequence_Alignment(FileNameA, FileNameB);
		}

		else if (TestToRun == 2)
		{
			//create vectors for storing values
			std::vector<char> SequenceA, SequenceB;

			SequenceA = get_nucleotide_sequences(FileNameA);
			SequenceB = get_nucleotide_sequences(FileNameB);

			int ASize = SequenceA.size(), BSize = SequenceB.size();
			int ScoringMatrixSize = (ASize + 1) * (BSize + 1);
			int DArraySize = ScoringMatrixSize;
			int AlignedSequenceSize = std::max(ASize, BSize);

			std::vector<char> ScoreDirectionsArray(DArraySize, '\0');

			std::vector<int> ScoringMatrix = build_initial_matrix(ScoringMatrixSize, ASize, BSize, ScoreDirectionsArray);

			std::vector<char> AlignedSequenceA;
			std::vector<char> AlignedSequenceB;

			//variable for counting correct computations, and variables for controlling the dimensions of a block
			int ThreadColumns = TILE_SIZE, ThreadRows = TILE_SIZE;

			//pointers for performing matrix multiplication in parallel using GPU
			char* d_SequenceA;
			char* d_SequenceB;
			int* d_ScoringMatrix;
			char* d_DirectionArray;
			char* d_AlignedSequenceA;
			char* d_AlignedSequenceB;

			//float variables for tracking speed of kernel execution
			float TimeInMS = 0.0;

			//allocate memory for two arrays to be multiplied and two additional arrays for storing results from shared and global matrix
			//multiplication
			cudaMalloc((void**)&d_SequenceA, sizeof(char) * ASize);
			cudaMalloc((void**)&d_SequenceB, sizeof(char) * BSize);
			cudaMalloc((void**)&d_ScoringMatrix, sizeof(int) * ScoringMatrixSize);
			cudaMalloc((void**)&d_DirectionArray, sizeof(char) * DArraySize);


			//create CUDA events for tracking speed of sequence alignment
			cudaEvent_t start, stop;
			cudaEventCreate(&start);
			cudaEventCreate(&stop);

			//copy the two matrices to be multiplied over to the GPU
			cudaMemcpy((void*)d_SequenceA, (void*)&SequenceA[0], sizeof(char) * ASize, cudaMemcpyHostToDevice);
			cudaMemcpy((void*)d_SequenceB, (void*)&SequenceB[0], sizeof(char) * BSize, cudaMemcpyHostToDevice);
			cudaMemcpy((void*)d_ScoringMatrix, (void*)&ScoringMatrix[0], sizeof(int) * ScoringMatrixSize, cudaMemcpyHostToDevice);
			cudaMemcpy((void*)d_DirectionArray, (void*)&ScoreDirectionsArray[0], sizeof(char) * DArraySize, cudaMemcpyHostToDevice);


			int TotalTileRows = std::ceil(float(BSize) / TILE_SIZE);
			int TotalTileColumns = std::ceil(float(ASize) / TILE_SIZE);
			int TotalDiagonals = TotalTileRows + TotalTileColumns - 1;

			//CUDA start event for global matrix multiplication
			cudaEventRecord(start);

			for (int i = 0; i < TotalDiagonals; i++)
			{
				int FirstRowInCurrentDiagonal = max(0, i - (TotalTileColumns - 1));
				int LastColumnCurrentDiagonal = min(i, (TotalTileRows - 1));
				int TilesInCurrentDiagonal = LastColumnCurrentDiagonal - FirstRowInCurrentDiagonal + 1;
				dim3 grid(TilesInCurrentDiagonal);


				find_path << < grid, TILE_SIZE >> > (d_ScoringMatrix, d_DirectionArray, d_SequenceA, d_SequenceB, ASize, BSize, FirstRowInCurrentDiagonal, i);
			}

			//CUDA end event for global matrix multiplication
			cudaEventRecord(stop);

			//wait for global stop
			cudaEventSynchronize(stop);

			//copy both result arrays back to CPU
			cudaMemcpy((void*)&ScoringMatrix[0], (void*)d_ScoringMatrix, sizeof(int) * ScoringMatrixSize, cudaMemcpyDeviceToHost);
			cudaMemcpy((void*)&ScoreDirectionsArray[0], (void*)d_DirectionArray, sizeof(char) * DArraySize, cudaMemcpyDeviceToHost);

			//calculate run times using CUDA start and stop events
			cudaEventElapsedTime(&TimeInMS, start, stop);

			//free memory allocated for matrix multiplication
			cudaFree(d_SequenceA);
			cudaFree(d_SequenceB);
			cudaFree(d_ScoringMatrix);
			cudaFree(d_DirectionArray);

			traceback_for_alignment(ASize, BSize, ScoreDirectionsArray, SequenceA, SequenceB, AlignedSequenceA, AlignedSequenceB);
			results_check(AlignedSequenceA, AlignedSequenceB);

			std::cout << "Similarity Score: " << ScoringMatrix[ScoringMatrix.size() - 1] << std::endl;

			//output runtimes for shared and global memory matrix multiplications
			std::cout << "Execution time using global memory: " << TimeInMS << "ms" << std::endl;
		}

		else if (TestToRun == 3)
		{
			std::vector<char> Sq1 = loadSequence(FileNameA);
			std::vector<char> Sq2 = loadSequence(FileNameB);
			
			auto EventStart = std::chrono::high_resolution_clock::now();
			std::string BestLocalAlignment = SmithWatermanSequential(Sq1, Sq2);
			auto EventEnd = std::chrono::high_resolution_clock::now();

			//calculate run time
			std::chrono::duration<double, std::milli> ExecutionTime = EventEnd - EventStart;
			std::cout << "Alignment:\n" << BestLocalAlignment << std::endl;

				//output run time on CPU
	std::cout << "Execution time using CPU: " << ExecutionTime.count() << "ms" << std::endl;
		}

		else if (TestToRun == 4)
		{
			std::vector<char> Sq1 = loadSequence(FileNameA);
			std::vector<char> Sq2 = loadSequence(FileNameB);
			std::cout << "Loaded " << Sq1.size() << " and " << Sq2.size() << " bases" << std::endl;

			cudaFree(0);   // forces CUDA to initialize before timing starts

			auto start = std::chrono::high_resolution_clock::now();
			std::string result = SmithWaterman(Sq1, Sq2);
			auto end = std::chrono::high_resolution_clock::now();

			std::chrono::duration<double, std::milli> elapsed = end - start;

			std::cout << "Alignment:\n" << result << std::endl;
			std::cout << "Time: " << elapsed.count() << " ms" << std::endl;
		}

		std::cout << "Would you like to run another test? (y/n)" << std::endl;
		std::cin >> exit;
	}

	return 0;
}
