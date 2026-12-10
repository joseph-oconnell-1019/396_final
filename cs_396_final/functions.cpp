#include "functions.h"

std::vector<char> get_nucleotide_sequences(std::string FileName)
{
	std::vector<char> StoredSequence;
	std::string CurrentLine;
	
	std::ifstream RawSequence(FileName);

	while (std::getline(RawSequence, CurrentLine))
	{
		for (int i = 0; i < CurrentLine.size(); i++)
		{
			StoredSequence.push_back(CurrentLine[i]);
		}
	}

	return StoredSequence;

}

std::vector<int> build_initial_matrix(int ScoringMatrixSize, int ASize, int BSize)
{
	std::vector<int> ScoringMatrix(ScoringMatrixSize, 0);
	int BValue = -1;

	for (int i = 1; i <= ASize; i++)
	{
		ScoringMatrix[i] -= i;
	}

	for (int i = ASize + 2; i < ScoringMatrixSize; i += ASize)
	{
		ScoringMatrix[i] = BValue;
		BValue -= 1;
	}

	return ScoringMatrix;
}

void find_path(std::vector<int>& ScoringMatrix, int ASize, int BSize, std::vector<char>& DirectionArray)
{
	for (int i = 0; i < ScoringMatrix.size(); i++)
	{
		if (i <= ASize || i % ASize + 1 == 0)
		{
			break;
		}

		else
		{
			int left = ScoringMatrix[i - 1];
			int up = ScoringMatrix[i - ASize];
			int diagonal = ScoringMatrix[i - 2];

			if (std::max(left, up, diagonal) == left)
			{
				ScoringMatrix[i] = left - 1;
				DirectionArray[i] = 'l';
				
			}

			else if (std::max(left, up, diagonal) == up)
			{
				ScoringMatrix[i] = up - 1;
				DirectionArray[i] = 'u';

			}

			else if (std::max(left, up, diagonal) == diagonal)
			{
				ScoringMatrix[i] = diagonal + 1;
				DirectionArray[i] = 'd';
			}
		}
	}
}

void traceback_for_alignment(int ASize, int BSize, std::vector<char>& DirectionArray, std::vector<char>& RawSequenceA, 
	std::vector<char>& RawSequenceB, std::vector<char>& AlignedSequenceA, std::vector<char>& AlignedSequenceB, int AlignedSequenceSize)
{
	int i = ASize, j = BSize;

	while (i != 0 || j != 0)
	{
		int CurrentIndex = i * ASize + j;
		if (DirectionArray[CurrentIndex] == 'l')
		{
			AlignedSequenceA[AlignedSequenceSize - (ASize - i)] = '-';
			AlignedSequenceB[AlignedSequenceSize - (BSize - j)] = RawSequenceB[j];
			j -= 1;
		}

		else if (DirectionArray[CurrentIndex] == 'u')
		{
			AlignedSequenceA[AlignedSequenceSize - (ASize - i)] = RawSequenceA[i];
			AlignedSequenceB[AlignedSequenceSize - (BSize - j)] = '-';
			i -= 1;
		}

		else if (DirectionArray[CurrentIndex] == 'd')
		{
			AlignedSequenceA[AlignedSequenceSize - (ASize - i)] = RawSequenceA[i];
			AlignedSequenceB[AlignedSequenceSize - (BSize - j)] = RawSequenceB[j];
			i -= 1;
			j -= 1;
		}
	}
}

void results_check(std::vector<char>& AlignedSequenceA, std::vector<char>& AlignedSequenceB)
{
	for (int i = 0; i < 30; i++)
	{
		std::cout << AlignedSequenceA[i] << " ";
	}

	std::cout << std::endl;

	for (int i = 0; i < 30; i++)
	{
		std::cout << AlignedSequenceB[i] << " ";
	}
}