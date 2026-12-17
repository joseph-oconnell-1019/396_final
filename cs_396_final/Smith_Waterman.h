#include <vector>
#include <string>
#include <algorithm>
#include <iostream>

// Constant Incremential Gap Penalty
// Similarity Score
int S(char a, char b);
std::string SmithWatermanSequential(std::vector<char>& Sq1, std::vector<char>& Sq2);

// Constant Incremential Gap Penalty
const int W = 2;
