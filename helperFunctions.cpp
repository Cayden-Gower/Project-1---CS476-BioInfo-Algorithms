#include "helperFunctions.h"


/*
    @brief: Function to get user input for file names and gap penalty
    @param: 
            file1 - string reference to store first amino acid sequence file name
            file2 - string reference to store second amino acid sequence file name
            matrixFile - string reference to store substitution matrix file name
            gapPenalty - integer reference to store gap penalty
*/
void getUserInput(std::string &file1, std::string &file2, std::string &matrixFile, int &alignmentType, int &gapPenalty) {


    std::cout << "Please input the name of two amino acid sequence files: " << std::endl;
    std::cout << "File 1: ";
    std::cin >> file1; // stores the first file name for retrieving amino acid sequences
    std::cout << "File 2: ";
    std::cin >> file2; // stores the second file name for retrieving amino acid sequences


    std::cout << "Please input the name of the substitution matrix file: ";
    std::cin >> matrixFile; // stores the file name for retrieving the substitution matrix


    std::cout << "Please input the type of alignment (1 for Global, 2 for Local, 3 for Semi-Global): ";
    std::cin >> alignmentType; // stores the alignment type
    if (alignmentType < 1 || alignmentType > 3) {
        std::cerr << "Error: Invalid alignment type. Please enter 1, 2, or 3." << std::endl;
        exit(1);
    }

    
    std::cout << "Please input the gap penalty (a negative integer): ";
    std::cin >> gapPenalty; // stores the gap penalty

    if (!isValidFile(file1)) {
        exit(1);
    }
    if (!isValidFile(file2)) {
        exit(1);
    }
    if (!isValidFile(matrixFile)) {
        exit(1);
    }

    std::cout << "File 1: " << file1 << std::endl;
    std::cout << "File 2: " << file2 << std::endl;
    std::cout << "Substitution Matrix File: " << matrixFile << std::endl;
    std::cout << "Gap Penalty: " << gapPenalty << std::endl;

    if (gapPenalty >= 0) {
        std::cerr << "Error: Gap penalty must be a negative integer." << std::endl;
        exit(1);
    }
}

/*
    @brief: Function to check if a file can be opened
    @param: filename - string reference of the file name to be checked
    @return: true if the file can be opened, false otherwise
*/

bool isValidFile(const std::string &filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return false;
    }
    file.close();
    return true;
}

/*

*/
void loadSubstitutionMatrix(std::ifstream &subMatrixFile, std::vector<std::vector<int>> *substitutionMatrix,
    std::ifstream &seqFile1, std::ifstream &seqFile2, std::string *sequence1, std::string *sequence2) {

    std::string matrixLine;

    //Skip lines with descriptions
    getline(seqFile1, matrixLine);
    getline(seqFile2, matrixLine);

    //Store sequences from files into strings
    getline(seqFile1, *sequence1);
    getline(seqFile2, *sequence2);


    //Skip description line (starts with >)
    std::getline(subMatrixFile, matrixLine);

    // Skip header line (AA labels)
    std::getline(subMatrixFile, matrixLine);
    for (int i = 0; i < 20; i++) {
        if (!std::getline(subMatrixFile, matrixLine)) {
            std::cerr << "Error: not enough rows in substitution matrix.\n";
            exit(1);
        }

        std::istringstream iss(matrixLine);
        std::string score;
        for (int j = 0; j < 20; j++) {
            if (!std::getline(iss, score, ',')) {
                std::cerr << "Error: not enough columns in row " << i << ".\n";
                exit(1);
            }
            try {
                (*substitutionMatrix)[i][j] = std::stoi(score);
            } catch (...) {
                std::cerr << "Error: invalid matrix entry '" << score
                          << "' at row " << i << ", col " << j << std::endl;
                exit(1);
            }
        }
    }

    // For debugging: print the loaded substitution matrix
    std::cout << "Loaded Substitution Matrix:" << std::endl;
    for (const auto &row : *substitutionMatrix) {
        for (const auto &val : row) {
            std::cout << val << "\t";
        }
        std::cout << std::endl;
    }
}

