
//libraries
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "functions.h"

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
		std::cout << "4 - Global Sequence Alignment (PARALLEL)" << std::endl;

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

		std::cout << "Would you like to run another test? (y/n)" << std::endl;
		std::cin >> exit;
	}

	return 0;
}
