#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <fstream>
#include <sstream>

void getUserInput(std::string &file1, std::string &file2, std::string &matrixFile, int &alignmentType, int &gapPenalty);
bool isValidFile(const std::string &filename);
void loadSubstitutionMatrix(std::ifstream &subMatrixFile, std::vector<std::vector<int>> *substitutionMatrix,
                            std::ifstream &seqFile1, std::ifstream &seqFile2, std::string *sequence1, std::string *sequence2);