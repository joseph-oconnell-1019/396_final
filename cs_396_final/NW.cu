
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

__global__ void find_path(int* ScoringMatrix, char* DirectionArray)
{

}

__global__ void traceback(char* SequenceA, char* SequenceB, char* DirectionArray, char* AlignedSequenceA, char* AlignedSequenceB)
{

}

//main function for executing matrix multiplications
int main()
{


	//create vectors for storing values
	std::vector<char> SequenceA, SequenceB;
	std::string FileNameA = "Covid_RNA_Sequence_2019.txt", FileNameB = "Covid_RNA_Sequence_2026.txt";

	SequenceA = get_nucleotide_sequences(FileNameA);
	SequenceB = get_nucleotide_sequences(FileNameB);

	int ASize = SequenceA.size(), BSize = SequenceB.size();
	int ScoringMatrixSize = ASize * BSize;
	int DArraySize = ScoringMatrixSize;
	int AlignedSequenceSize = std::max(ASize, BSize);

	std::vector<int> ScoringMatrix(ScoringMatrixSize, 0);

	ScoringMatrix = build_initial_matrix(ScoringMatrixSize, ASize, BSize);

	std::vector<char> ScoreDirectionsArray(DArraySize, '\0');
	std::vector<char> AlignedSequenceA(AlignedSequenceSize, '\0');
	std::vector<char> AlignedSequenceB(AlignedSequenceSize, '\0');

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
	cudaMalloc((void**)&d_AlignedSequenceA, sizeof(char) * AlignedSequenceSize);
	cudaMalloc((void**)&d_AlignedSequenceB, sizeof(char) * AlignedSequenceSize);


	//create CUDA events for tracking speed of matrix multiplication
	cudaEvent_t start, stop;
	cudaEventCreate(&start);
	cudaEventCreate(&stop);

	//copy the two matrices to be multiplied over to the GPU
	cudaMemcpy((void*)d_SequenceA, (void*)&SequenceA[0], sizeof(char) * ASize, cudaMemcpyHostToDevice);
	cudaMemcpy((void*)d_SequenceB, (void*)&SequenceA[0], sizeof(char) * BSize, cudaMemcpyHostToDevice);
	cudaMemcpy((void*)d_ScoringMatrix, (void*)&ScoringMatrix[0], sizeof(char) * ScoringMatrixSize, cudaMemcpyHostToDevice);

	//specify how many blocks will be created. 
	//divide total columns by how many columns are in a block
	//divide total rows by how many rows are in a block
	dim3 grid(std::ceil(float(ASize) / ThreadColumns), std::ceil(float(BSize) / ThreadRows));

	//specify the dimensions of a block, columns by rows
	dim3 threads(ThreadColumns, ThreadRows);

	//CUDA start event for global matrix multiplication
	cudaEventRecord(start);

	//KERNAL HERE

	//CUDA end event for global matrix multiplication
	cudaEventRecord(stop);

	//wait for global stop
	cudaEventSynchronize(stop);

	//copy both result arrays back to CPU
	cudaMemcpy((void*)&AlignedSequenceA[0], (void*)d_AlignedSequenceA, sizeof(double) * AlignedSequenceSize, cudaMemcpyDeviceToHost);
	cudaMemcpy((void*)&AlignedSequenceB[0], (void*)d_AlignedSequenceB, sizeof(double) * AlignedSequenceSize, cudaMemcpyDeviceToHost);

	//calculate run times using CUDA start and stop events
	cudaEventElapsedTime(&TimeInMS, start, stop);

	//free memory allocated for matrix multiplication
	cudaFree(d_SequenceA);
	cudaFree(d_SequenceB);
	cudaFree(d_ScoringMatrix);
	cudaFree(d_DirectionArray);
	cudaFree(d_AlignedSequenceA);
	cudaFree(d_AlignedSequenceB);

	//output runtimes for shared and global memory matrix multiplications
	std::cout << "Execution time using global memory: " << TimeInMS << "ms" << std::endl;

	return 0;
}
