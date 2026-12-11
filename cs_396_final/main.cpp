# include "functions.h"

int main(void)
{
	std::vector<char> SequenceA, SequenceB;
	std::string FileNameA = "Covid_RNA_Sequence_2019.txt", FileNameB = "Covid_RNA_Sequence_2026.txt";

	SequenceA = get_nucleotide_sequences(FileNameA);
	SequenceB = get_nucleotide_sequences(FileNameB);

	int ASize = SequenceA.size(), BSize = SequenceB.size();
	int ScoringMatrixSize = ASize * BSize;
	int DArraySize = ASize * BSize;
	int AlignedSequenceSize = std::max(ASize, BSize);

	std::vector<int> ScoringMatrix(ScoringMatrixSize, 0);

	ScoringMatrix = build_initial_matrix(ScoringMatrixSize, ASize, BSize);

	std::vector<char> ScoreDirectionsArray(DArraySize, '\0');

	find_path(ScoringMatrix, ASize, BSize, ScoreDirectionsArray);

	std::vector<char> AlignedSequenceA(AlignedSequenceSize, '\0');
	std::vector<char> AlignedSequenceB(AlignedSequenceSize, '\0');

	traceback_for_alignment(ASize, BSize, ScoreDirectionsArray, SequenceA, SequenceB, AlignedSequenceA, AlignedSequenceB, AlignedSequenceSize);

	results_check(AlignedSequenceA, AlignedSequenceB);
	
	return 0;
}