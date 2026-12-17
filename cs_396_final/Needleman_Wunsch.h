//libraries
#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>
#include <chrono>

//function prototypes
std::vector<char> get_nucleotide_sequences(std::string FileName);

std::vector<int> build_initial_matrix(int ScoringMatrixSize, int ASize, int BSize, std::vector<char>& DirectionArray);

void find_path(std::vector<int>& ScoringMatrix, int ASize, int BSize, std::vector<char>& DirectionArray, std::vector<char>& RawSequenceA, std::vector<char>& RawSequenceB);

void traceback_for_alignment(int ASize, int BSize, std::vector<char>& DirectionArray, std::vector<char>& RawSequenceA, 
	std::vector<char>& RawSequenceB, std::vector<char>& AlignedSequenceA, std::vector<char>& AlignedSequenceB);

void results_check(std::vector<char>& AlignedSequenceA, std::vector<char>& AlignedSequenceB);

void CPU_Sequence_Alignment(std::string FileNameA, std::string FileNameB);
