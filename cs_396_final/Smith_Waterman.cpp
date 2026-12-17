/*
* Name: Adam Sessions
* Class: CS-396 Parallel Computing
* This is an implementation of the Smith and Waterman algorithm for RNA alignment
* This is a dynamic programing algorithm that uses a scoring matrix based on two RNA segments from Covid-19.
*/

#include "Smith_Waterman.h"

// Similarity Score
int S(char a, char b) {
	if (a == b) {
		return 3;
	}
	return -3;
}

std::string SmithWatermanSequential(std::vector<char>& Sq1, std::vector<char>& Sq2) {
	int Largest = 0;
	int Largestx = 0;
	int Largesty = 0;
	// create scoring matrix Sq1 x Sq2 initalized to 0
	std::vector <std::vector<int>> H(Sq1.size() + 1, std::vector<int>(Sq2.size() + 1, 0));
	// fill the scoring matrix
	for (int i = 1; i <= Sq1.size(); i++) {
		for (int j = 1; j <= Sq2.size(); j++) {
			H[i][j] = std::max({ H[i - 1][j - 1] + S(Sq1[i - 1], Sq2[j - 1]), H[i - 1][j] - W, H[i][j - 1] - W, 0 });
			if (H[i][j] > Largest) {
				Largest = H[i][j];
				Largestx = i;
				Largesty = j;
			}
		}
	}
	// trace back from the highest score in the scoring matrix
	// and move to the next highest value until you get to a cell with zero.
	std::string AlignmentResult1, AlignmentResult2;

	int i = Largestx;
	int j = Largesty;

	while (i > 0 && j > 0 && H[i][j] > 0) {

		int scoreDiag = H[i - 1][j - 1] + (S(Sq1[i - 1], Sq2[j - 1]));
		int scoreUp = H[i - 1][j] - W;
		int scoreLeft = H[i][j - 1] - W;

		if (H[i][j] == scoreDiag) {
			i--;
			j--;
			AlignmentResult1 += Sq1[i];
			AlignmentResult2 += Sq2[j];
		}
		else if (H[i][j] == scoreLeft) {
			j--;
			AlignmentResult1 += "-";
			AlignmentResult2 += Sq2[j];
		}
		else if (H[i][j] == scoreUp) {
			i--;
			AlignmentResult1 += Sq1[i];
			AlignmentResult2 += "-";
		}
	}

	std::reverse(AlignmentResult1.begin(), AlignmentResult1.end());
	std::reverse(AlignmentResult2.begin(), AlignmentResult2.end());

	std::cout << "Similarity Score: " << Largest << std::endl;

	return AlignmentResult1 + "\n" +AlignmentResult2;
}
