#include "Needleman_Wunsch.h"

std::vector<char> get_nucleotide_sequences(std::string FileName)
{
	std::vector<char> StoredSequence;
	std::string CurrentLine;
	
	std::ifstream RawSequence(FileName);

	while (std::getline(RawSequence, CurrentLine))
	{
		if(!CurrentLine.empty() && CurrentLine[0] == '>')
		{
			continue;
		}
		
		for (int i = 0; i < CurrentLine.size(); i++)
		{
			if(std::isalpha(CurrentLine[i]))
			{
				StoredSequence.push_back(CurrentLine[i]);
			}
		}
	}

	return StoredSequence;

}

std::vector<int> build_initial_matrix(int ScoringMatrixSize, int ASize, int BSize, std::vector<char>& DirectionArray)
{
	std::vector<int> ScoringMatrix(ScoringMatrixSize, 0);
	int BValue = -1;

	for (int i = 1; i <= ASize; i++)
	{
		ScoringMatrix[i] -= i;
		DirectionArray[i] = 'l';
	}

	for (int i = ASize + 1; i < ScoringMatrixSize; i += ASize + 1)
	{
		ScoringMatrix[i] = BValue;
		DirectionArray[i] = 'u';
		BValue -= 1;
	}

	return ScoringMatrix;
}

void find_path(std::vector<int>& ScoringMatrix, int ASize, int BSize, std::vector<char>& DirectionArray, std::vector<char>& RawSequenceA, std::vector<char>& RawSequenceB)
{
	for (int i = 0; i < ScoringMatrix.size(); i++)
	{
		if (i <= ASize || i % (ASize + 1) == 0)
		{
			continue;
		}

		else
		{
			int matching_characters = (RawSequenceA[i % (ASize + 1) - 1] == RawSequenceB[i / (ASize + 1) - 1]) ? 1 : -1;
			
			int left = ScoringMatrix[i - 1] - 1;
			int up = ScoringMatrix[i - (ASize + 1)] - 1;
			int diagonal = ScoringMatrix[i - (ASize + 1) - 1] + matching_characters;

			if (std::max({left, up, diagonal}) == left)
			{
				ScoringMatrix[i] = left;
				DirectionArray[i] = 'l';
				
			}

			else if (std::max({left, up, diagonal}) == up)
			{
				ScoringMatrix[i] = up;
				DirectionArray[i] = 'u';

			}

			else if (std::max({left, up, diagonal}) == diagonal)
			{
				ScoringMatrix[i] = diagonal;
				DirectionArray[i] = 'd';
			}
		}
	}
}

void traceback_for_alignment(int ASize, int BSize, std::vector<char>& DirectionArray, std::vector<char>& RawSequenceA, 
	std::vector<char>& RawSequenceB, std::vector<char>& AlignedSequenceA, std::vector<char>& AlignedSequenceB)
{
	int i = ASize, j = BSize;

	while (i != 0 || j != 0)
	{
		int CurrentIndex = j * (ASize + 1) + i;
		if (DirectionArray[CurrentIndex] == 'l')
		{
			AlignedSequenceA.push_back(RawSequenceA[i - 1]);
			AlignedSequenceB.push_back('-');
			i -= 1;
		}

		else if (DirectionArray[CurrentIndex] == 'u')
		{
			AlignedSequenceA.push_back('-');
			AlignedSequenceB.push_back(RawSequenceB[j - 1]);
			j -= 1;
		}

		else if (DirectionArray[CurrentIndex] == 'd')
		{
			AlignedSequenceA.push_back(RawSequenceA[i - 1]);
			AlignedSequenceB.push_back(RawSequenceB[j - 1]);
			i -= 1;
			j -= 1;
		}
	}

	std::reverse(AlignedSequenceA.begin(), AlignedSequenceA.end());
	std::reverse(AlignedSequenceB.begin(), AlignedSequenceB.end());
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

void CPU_Sequence_Alignment(std::string FileNameA, std::string FileNameB)
{
	std::vector<char> SequenceA, SequenceB;

	SequenceA = get_nucleotide_sequences(FileNameA);
	SequenceB = get_nucleotide_sequences(FileNameB);

	int ASize = SequenceA.size(), BSize = SequenceB.size();
	int ScoringMatrixSize = (ASize + 1) * (BSize + 1);
	int DArraySize = (ASize + 1) * (BSize + 1);
	int AlignedSequenceSize = std::max(ASize, BSize);

	std::vector<char> ScoreDirectionsArray(DArraySize, '\0');

	std::vector<int> ScoringMatrix = build_initial_matrix(ScoringMatrixSize, ASize, BSize, ScoreDirectionsArray);

	std::vector<char> AlignedSequenceA;
	std::vector<char> AlignedSequenceB;

	auto EventStart = std::chrono::high_resolution_clock::now();

	find_path(ScoringMatrix, ASize, BSize, ScoreDirectionsArray, SequenceA, SequenceB);

	auto EventEnd = std::chrono::high_resolution_clock::now();

	traceback_for_alignment(ASize, BSize, ScoreDirectionsArray, SequenceA, SequenceB, AlignedSequenceA, AlignedSequenceB);

	results_check(AlignedSequenceA, AlignedSequenceB);

	//calculate run time
	std::chrono::duration<double, std::milli> ExecutionTime = EventEnd - EventStart;

	//output run time on CPU
	std::cout << "Execution time using CPU: " << ExecutionTime.count() << "ms" << std::endl;
	std::cout << "Similarity Score: " << ScoringMatrix[ScoringMatrix.size() - 1] << std::endl;
}