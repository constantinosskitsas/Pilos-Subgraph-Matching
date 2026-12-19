#include "IO.h"
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
#include <Eigen/Core>
#include <Eigen/StdVector>
#include <Eigen/Dense>
#include <utility>

using namespace std;
using namespace Eigen;

// Loads the offline eigenvalue index (CSV, one row per data vertex).
// Streams the file through a fixed buffer and parses each field with strtof, the same
// conversion std::stof performs, so every stored value is identical to the former
// getline/stringstream/stof loader. Only the first maxCols columns are kept (the filter
// reads at most 30); rows beyond maxRows are ignored.
void openData1(string fileToOpen, float **&eigsData, int maxCols, size_t maxRows)
{
    FILE *f = std::fopen(fileToOpen.c_str(), "rb");
    if (!f)
    {
        std::cerr << "cannot open eigen index " << fileToOpen << std::endl;
        return;
    }
    const size_t BUF = 1 << 24;
    std::vector<char> buf(BUF + 1);
    size_t carry = 0;
    size_t row = 0;
    auto parseLine = [&](char *p, char *lineEnd)
    {
        if (row >= maxRows)
            return;
        int col = 0;
        while (p < lineEnd)
        {
            char *q = (char *)std::memchr(p, ',', lineEnd - p);
            if (q == nullptr)
                q = lineEnd;
            if (col < maxCols)
                eigsData[row][col] = std::strtof(p, nullptr);
            col++;
            p = q + 1;
        }
        row++;
    };
    for (;;)
    {
        size_t n = std::fread(buf.data() + carry, 1, BUF - carry, f);
        size_t len = carry + n;
        bool eof = (n == 0);
        if (len == 0)
            break;
        size_t parseEnd; // parse complete lines in [0, parseEnd)
        if (eof)
        {
            buf[len] = '\n'; // terminate the last line (no trailing newline in saved files)
            parseEnd = len + 1;
        }
        else
        {
            char *lastNL = (char *)memrchr(buf.data(), '\n', len);
            if (lastNL == nullptr)
            { // a single line longer than the buffer: grow
                buf.resize(buf.size() * 2);
                carry = len;
                continue;
            }
            parseEnd = (lastNL - buf.data()) + 1;
        }
        char *p = buf.data();
        char *end = buf.data() + parseEnd;
        while (p < end)
        {
            char *nl = (char *)std::memchr(p, '\n', end - p);
            parseLine(p, nl);
            p = nl + 1;
        }
        if (eof)
            break;
        carry = len - parseEnd;
        std::memmove(buf.data(), buf.data() + parseEnd, carry);
    }
    std::fclose(f);
}
MatrixXd openData(string fileToOpen)
{

    // the inspiration for creating this function was drawn from here (I did NOT copy and paste the code)
    // https://stackoverflow.com/questions/34247057/how-to-read-csv-file-and-assign-to-eigen-matrix

    // the input is the file: "fileToOpen.csv":
    // a,b,c
    // d,e,f
    // This function converts input file data into the Eigen matrix format

    // the matrix entries are stored in this variable row-wise. For example if we have the matrix:
    // M=[a b c
    //    d e f]
    // the entries are stored as matrixEntries=[a,b,c,d,e,f], that is the variable "matrixEntries" is a row vector
    // later on, this vector is mapped into the Eigen matrix format
    vector<double> matrixEntries;

    // in this object we store the data from the matrix
    ifstream matrixDataFile(fileToOpen);

    // this variable is used to store the row of the matrix that contains commas
    string matrixRowString;

    // this variable is used to store the matrix entry;
    string matrixEntry;

    // this variable is used to track the number of rows
    int matrixRowNumber = 0;

    while (getline(matrixDataFile, matrixRowString)) // here we read a row by row of matrixDataFile and store every line into the string variable matrixRowString
    {
        stringstream matrixRowStringStream(matrixRowString); // convert matrixRowString that is a string to a stream variable.

        while (getline(matrixRowStringStream, matrixEntry, ',')) // here we read pieces of the stream matrixRowStringStream until every comma, and store the resulting character into the matrixEntry
        {
            matrixEntries.emplace_back(stod(matrixEntry)); // here we convert the string to double and fill in the row vector storing all the matrix entries
        }
        matrixRowNumber++; // update the column numbers
    }

    // here we convet the vector variable into the matrix and return the resulting object,
    // note that matrixEntries.data() is the pointer to the first memory location at which the entries of the vector matrixEntries are stored;
    return Map<Matrix<double, Dynamic, Dynamic, RowMajor>>(matrixEntries.data(), matrixRowNumber, matrixEntries.size() / matrixRowNumber);
}
void saveData(string fileName, MatrixXd matrix)
{
    // https://eigen.tuxfamily.org/dox/structEigen_1_1IOFormat.html
    const static IOFormat CSVFormat(FullPrecision, DontAlignCols, ", ", "\n");

    ofstream file(fileName);
    if (file.is_open())
    {
        file << matrix.format(CSVFormat);
        cout << fileName << endl;
        file.close();
    }
}