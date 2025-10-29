#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <map>
#include "helperFunctions.h"
#include <iomanip>

/*
    Note: to compile this file, open developer cmd prompt and navigate to this direectory: C:\CS446

    code .
*/

int main() {


    //User input variables for use in function call
    std::string file1, file2;
    std::string matrixFile;
    int alignmentType;
    int gapPenalty;
    std::string sequence1;
    std::string sequence2;

    //Function receives user input for file names and gap penalty
    getUserInput(file1, file2, matrixFile, alignmentType, gapPenalty);

    std::ifstream seqFile1(file1);
    std::ifstream seqFile2(file2);
    std::ifstream subMatrixFile(matrixFile);
    std::string line;
    std::string matrixLine;

    int vectorSize;
    int sequence1Length = sequence1.length();
    int sequence2Length = sequence2.length();
    vectorSize = std::max(sequence1Length, sequence2Length);
    std::vector<std::vector<int>> substitutionMatrix(20, std::vector<int>(20));

    //Load substitution matrix and two sequences from files
    
    loadSubstitutionMatrix(subMatrixFile, &substitutionMatrix, seqFile1, seqFile2, &sequence1, &sequence2);

    /*
        At this point, we have all of the user input files loaded into the program.
        We have the two sequences stored in sequence1 and sequence2 strings.
        We have the substitution matrix stored in the 2D vector substitutionMatrix.
        We also have the alignment type and gap penalty stored in alignmentType and gapPenalty variables.
        From here, we can perform the appropriate alignment based on the alignmentType variable.
    */

    if (alignmentType == 1) //Global Alignment
    {
        std::cout << std::endl << "Global Alignment selected." << std::endl;
        std::cout << "Sequence 1: " << sequence1 << std::endl;
        std::cout << "Sequence 2: " << sequence2 << std::endl;

        //Create character to index mapping for substitution matrix
        std::map<char, int> substitutionMatrixChars{
            {'A', 0},  {'R', 1},  {'N', 2},  {'D', 3},
            {'C', 4},  {'Q', 5},  {'E', 6},  {'G', 7},
            {'H', 8},  {'I', 9},  {'L', 10}, {'K', 11}, 
            {'M', 12}, {'F', 13}, {'P', 14}, {'S', 15},
            {'T', 16}, {'W', 17}, {'Y', 18}, {'V', 19}
        };

        //Initialize optimization matrix for global alignment
        std::vector<std::vector<int>> optMatrix(sequence1.length() + 1, std::vector<int>(sequence2.length() + 1, 0));   

        //Initialize first row and column with gap penalties
        for (size_t i = 0; i <= sequence1.length(); ++i) 
        {
            optMatrix[i][0] = i * gapPenalty;
        }
        for (size_t j = 0; j <= sequence2.length(); ++j) 
        {
            optMatrix[0][j] = j * gapPenalty;
        }

        //Fill in the optimization matrix
        for (size_t i = 1; i <= sequence1.length(); ++i) 
        {
            for (size_t j = 1; j <= sequence2.length(); ++j) 
            {
                //Get substitution score from matrix
                char char1 = sequence1[i - 1]; //horizontal sequence character
                char char2 = sequence2[j - 1]; //vertical sequence character

                //The purpose of obtaining these indexes is to map the characters to their corresponding positions in the substitution matrix.
                //These indexes are used to find the corresponding position in the substitution matrix for a match/mismatch score.
                //Use char1/2 from above, and convert it to an index in the matrix using the map above
                int index1 = substitutionMatrixChars[char1];
                int index2 = substitutionMatrixChars[char2];

                //Calculate match score - opt matrix diaganal score + match score 
                int match = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2];

                //Calculate mismatch delete operation score - left opt matrix + gap 
                int deleteOp = optMatrix[i - 1][j] + gapPenalty;
              
                //Calculate mismatch insert operation score - top opt matrix + gap 
                int insertOp = optMatrix[i][j - 1] + gapPenalty;
                
                //Find max of the 3 scores, set that box to max value
                optMatrix[i][j] = std::max({match, deleteOp, insertOp});
            }
        }

        //Print out the optimization matrix for debugging
        std::cout << "Optimization Matrix:" << std::endl;
        for (const auto& row : optMatrix) 
        {
            for (const auto& val : row) 
            {
                std::cout << val << "\t";
            }
            std::cout << std::endl;
        }

        
        std::string alignedSeq1;
        std::string alignedSeq2;
        size_t i = sequence1.length(); //start in bottom right corner for backtracking
        size_t j = sequence2.length(); //start in bottom right corner for backtracking
        

        //Backtrack to top row or left column toget aligned sequences
        while (i > 0 && j > 0) 
        {
            //Gets current characters from both sequences
            char char1 = sequence1[i - 1];
            char char2 = sequence2[j - 1];

            //Maps characters to index in sub matrix
            int index1 = substitutionMatrixChars[char1];
            int index2 = substitutionMatrixChars[char2];
            
            //Calculate possible scores for comming to current cell
            int scoreDiag = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2]; //diagonal(match/mismatch)
            int scoreUp   = optMatrix[i - 1][j] + gapPenalty;                             //up(deletion in seq2)
            int scoreLeft = optMatrix[i][j - 1] + gapPenalty;                             //left(insert in seq1)

            //Find which move is optimal
            if (optMatrix[i][j] == scoreDiag) 
            {
                //Diagonal move, align char1 w/ char2
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                //Move diagonal (up and left)
                i--;
                j--;
            } 
            else if (optMatrix[i][j] == scoreUp) 
            {
                //Move up, char1 aligned w gap in seq2
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = '-' + alignedSeq2;
                //Moves up
                i--;
            } 
            else 
            {
                //Left move, char2 aligned w/ gap in seq1
                alignedSeq1 = '-' + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                //Move left
                j--;
            }
        }
        //Print out fully aligned sequence and alignment score
        std::cout << "Aligned Sequence 1: " << alignedSeq1 << std::endl;
        std::cout << "Aligned Sequence 2: " << alignedSeq2 << std::endl;
        //score given by bottom right box of matrix
        std::cout << "Score: " << optMatrix[sequence1.length()][sequence2.length()] << std::endl;


    } //--------------------END OF GLOBAL ALIGNMENT BLOCK------------------------
    else if (alignmentType == 2) 
    {
        std::cout << std::endl << "Local Alignment selected." << std::endl;
        std::cout << "Sequence 1: " << sequence1 << std::endl;
        std::cout << "Sequence 2: " << sequence2 << std::endl;

        //Create character to index mapping for substitution matrix
        std::map<char, int> substitutionMatrixChars{
            {'A', 0},  {'R', 1},  {'N', 2},  {'D', 3},
            {'C', 4},  {'Q', 5},  {'E', 6},  {'G', 7},
            {'H', 8},  {'I', 9},  {'L', 10}, {'K', 11}, 
            {'M', 12}, {'F', 13}, {'P', 14}, {'S', 15},
            {'T', 16}, {'W', 17}, {'Y', 18}, {'V', 19}
        };

        //Used for keeping track of max score in OPT matrix to backtrack from
        int maxScore = -100;
        int indexI = 0;
        int indexJ = 0;

        //Initialize optimization matrix for global alignment
        std::vector<std::vector<int>> optMatrix(sequence1.length() + 1, std::vector<int>(sequence2.length() + 1, 0));   

        //Initialize first row and column to all 0 as part of local alignment rules
        for (size_t i = 0; i <= sequence1.length(); ++i) 
        {
            optMatrix[i][0] = 0;
        }
        for (size_t j = 0; j <= sequence2.length(); ++j) 
        {
            optMatrix[0][j] = 0;
        }

        //Fill in the optimization matrix
        for (size_t i = 1; i <= sequence1.length(); ++i) 
        {
            for (size_t j = 1; j <= sequence2.length(); ++j) 
            {
                //Get substitution score from matrix
                char char1 = sequence1[i - 1]; //horizontal sequence character
                char char2 = sequence2[j - 1]; //vertical sequence character

                //The purpose of obtaining these indexes is to map the characters to their corresponding positions in the substitution matrix.
                //These indexes are used to find the corresponding position in the substitution matrix for a match/mismatch score.
                int index1 = substitutionMatrixChars[char1];
                int index2 = substitutionMatrixChars[char2];

                //if any of these ops are less than 0, set them equal to 0 as part of local alignment rules
                int match = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2];
                if (match < 0)
                {
                    match = 0;
                }
                int deleteOp = optMatrix[i - 1][j] + gapPenalty;
                if (deleteOp < 0)
                {
                    deleteOp = 0;
                }
                int insertOp = optMatrix[i][j - 1] + gapPenalty;
                if (insertOp < 0)
                {
                    insertOp = 0;
                }
                optMatrix[i][j] = std::max({match, deleteOp, insertOp});

                if (optMatrix[i][j] > maxScore) 
                {
                    maxScore = optMatrix[i][j];
                    indexI = i;
                    indexJ = j;
                }
            }
        }

        //Print out the optimization matrix for debugging
        std::cout << "Optimization Matrix:" << std::endl;
        for (const auto& row : optMatrix) 
        {
            for (const auto& val : row) 
            {
                std::cout << val << "\t";
            }
            std::cout << std::endl;
        }

        //Backtrack to get aligned sequences
        std::string alignedSeq1 = "";
        std::string alignedSeq2 = "";
        size_t i = indexI; //start at max score in OPT matrix for backtracking
        size_t j = indexJ; //start at max score in OPT matrix for backtracking
        

        
        while (i > 0 && j > 0 && optMatrix[i][j] > 0) 
        {
            char char1 = sequence1[i - 1];
            char char2 = sequence2[j - 1];
            int index1 = substitutionMatrixChars[char1];
            int index2 = substitutionMatrixChars[char2];

            int scoreDiag = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2];
            int scoreUp   = optMatrix[i - 1][j] + gapPenalty;
            int scoreLeft = optMatrix[i][j - 1] + gapPenalty;

            if (optMatrix[i][j] == scoreDiag) 
            {
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                i--;
                j--;
            } 
            else if (optMatrix[i][j] == scoreUp) 
            {
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = '-' + alignedSeq2;
                i--;
            } 
            else 
            {
                alignedSeq1 = '-' + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                j--;
            }
        }

        /*
            STILL NEED TO DOUBLE CHECK ALIGNMENT TO MAKE SURE IT IS DOING IT CORRECTLY
            ALSO THROWS EXCEPTION FOR OUT OF BOUNDS ACCESS ON sequenceC1/c2.txt
        */
        std::cout << "Aligned Sequence 1: " << alignedSeq1 << std::endl;
        std::cout << "Aligned Sequence 2: " << alignedSeq2 << std::endl;
        std::cout << "Score: " << maxScore << std::endl;
    } 
    else if (alignmentType == 3) 
    {
        std::cout << std::endl << "Semi-Global Alignment selected." << std::endl;
        std::cout << "Sequence 1: " << sequence1 << std::endl;
        std::cout << "Sequence 2: " << sequence2 << std::endl;

        //Create character to index mapping for substitution matrix
        std::map<char, int> substitutionMatrixChars{
            {'A', 0},  {'R', 1},  {'N', 2},  {'D', 3},
            {'C', 4},  {'Q', 5},  {'E', 6},  {'G', 7},
            {'H', 8},  {'I', 9},  {'L', 10}, {'K', 11}, 
            {'M', 12}, {'F', 13}, {'P', 14}, {'S', 15},
            {'T', 16}, {'W', 17}, {'Y', 18}, {'V', 19}
        };

        

        //Initialize optimization matrix for global alignment
        std::vector<std::vector<int>> optMatrix(sequence1.length() + 1, std::vector<int>(sequence2.length() + 1, 0));   

        //Initialize first row and column to all 0 as part of local alignment rules
        for (size_t i = 0; i <= sequence1.length(); ++i) 
        {
            optMatrix[i][0] = 0;
        }
        for (size_t j = 0; j <= sequence2.length(); ++j) 
        {
            optMatrix[0][j] = 0;
        }

        //Fill in the optimization matrix
        for (size_t i = 1; i <= sequence1.length(); ++i) 
        {
            for (size_t j = 1; j <= sequence2.length(); ++j) 
            {
                //Get substitution score from matrix
                char char1 = sequence1[i - 1]; //horizontal sequence character
                char char2 = sequence2[j - 1]; //vertical sequence character

                //The purpose of obtaining these indexes is to map the characters to their corresponding positions in the substitution matrix.
                //These indexes are used to find the corresponding position in the substitution matrix for a match/mismatch score.
                int index1 = substitutionMatrixChars[char1];
                int index2 = substitutionMatrixChars[char2];

                //if any of these ops are less than 0, set them equal to 0 as part of local alignment rules
                int match = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2];
                int deleteOp = optMatrix[i - 1][j] + gapPenalty;
                int insertOp = optMatrix[i][j - 1] + gapPenalty;
                optMatrix[i][j] = std::max({match, deleteOp, insertOp});
                

            }
        }
        //Used for keeping track of max score in OPT matrix to backtrack from
        int maxScore = optMatrix[0][0];
        int indexI = 0;
        int indexJ = 0;
        //Find max score in last row/column
        for (size_t i = 0; i <= sequence1.length(); ++i) 
        {
            //Checks last column for max score
            if (optMatrix[i][sequence2.length()] >= maxScore)
            {
                maxScore = optMatrix[i][sequence2.length()];
                indexI = i;
                indexJ = sequence2.length();
            }
        }
        for (size_t j = 0; j <= sequence2.length(); ++j) 
        {
            //Checks last row for max score
            if (optMatrix[sequence1.length()][j] >= maxScore) 
            {
                maxScore = optMatrix[sequence1.length()][j];
                indexI = sequence1.length();
                indexJ = j;
            }
        }

        //Print out the optimization matrix for debugging
        std::cout << "Optimization Matrix:" << std::endl;
        for (const auto& row : optMatrix) 
        {
            for (const auto& val : row) 
            {
                std::cout << val << "\t";
            }
            std::cout << std::endl;
        }

        
        std::string alignedSeq1;
        std::string alignedSeq2;
        size_t i = indexI; //start at max score in OPT matrix for backtracking
        size_t j = indexJ; //start at max score in OPT matrix for backtracking
        //Backtrack to get aligned sequences
        while (i > 0 || j > 0) 
        {
            char char1 = sequence1[i - 1];
            char char2 = sequence2[j - 1];
            int index1 = substitutionMatrixChars[char1];
            int index2 = substitutionMatrixChars[char2];

            int scoreDiag = optMatrix[i - 1][j - 1] + substitutionMatrix[index1][index2];
            int scoreUp   = optMatrix[i - 1][j] + gapPenalty;
            int scoreLeft = optMatrix[i][j - 1] + gapPenalty;

            if (optMatrix[i][j] == scoreDiag) 
            {
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                i--;
                j--;
            } 
            else if (optMatrix[i][j] == scoreUp) 
            {
                alignedSeq1 = char1 + alignedSeq1;
                alignedSeq2 = '-' + alignedSeq2;
                i--;
            } 
            else if (optMatrix[i][j] == scoreLeft)
            {
                alignedSeq1 = '-' + alignedSeq1;
                alignedSeq2 = char2 + alignedSeq2;
                j--;
            }
            else if (i > 0) 
            {
                alignedSeq1 = sequence1[i - 1] + alignedSeq1;
                alignedSeq2 = '-' + alignedSeq2;
                i--;
            } 
            else 
            {
                alignedSeq1 = '-' + alignedSeq1;
                alignedSeq2 = sequence2[j - 1] + alignedSeq2;
                j--;
            }
        }
        if (alignedSeq1 == ""|| alignedSeq2 == "") 
        {
                std::cout << "Alignment not possible, backtracking started at edge due to no greater scores." << std::endl;
        }
        else
        {
                std::cout << "Aligned Sequence 1: " << alignedSeq1 << std::endl;
                std::cout << "Aligned Sequence 2: " << alignedSeq2 << std::endl;
                std::cout << "Score: " << maxScore << std::endl;
        }
        return 0;
    }

}

