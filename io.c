#include "cluster.h"
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <float.h>
#include <unistd.h>

/* Function: OpenInFile
 * Usage: istream=OpenInFile(ifile)
 * ----------------------
 * This functions attempts to open a file using the name
 * passed into it, and reports an error if it fails, otherwise
 * returns a file handle for reading.
 */

static struct stat inputFile;

FILE* OpenInFile(char *ifile){

  FILE *istream;

  if (stat(ifile, &inputFile)!=0 || !S_ISREG(inputFile.st_mode))
    Error("Expected a regular input file: %s", ifile);
  if ((istream = fopen(ifile, "rb")) == NULL){ /* Open the file OK? */
    Error("\nError opening input\n");		/* NO, say so */
  } /* end if */
  if (fstat(fileno(istream), &inputFile)!=0 || !S_ISREG(inputFile.st_mode))
    Error("Expected a regular input file: %s", ifile);

  return (istream);
}

static void CheckOutputIdentity(const char *path, const struct stat *output){
  if (inputFile.st_dev==output->st_dev && inputFile.st_ino==output->st_ino)
    Error("Output would overwrite the input file: %s", path);
}

static void CheckOutputPath(const char *path){
  struct stat output;
  if (stat(path, &output)==0) CheckOutputIdentity(path, &output);
}

void CheckNewOutputFile(const char *path){
  struct stat output;
  CheckOutputPath(path);
  if (!gForce && lstat(path, &output)==0)
    Error("Output already exists: %s. Use --force to replace it.", path);
}

/*
 * Function: MakeFileNames
 * Usage: MakeFileNames(ifile, &gtrFileName, &cdtFileName, &atrFileName)
 * -----------------------------------------------------------------------
 * This function simply determines from the name of the input file, what the
 * output files should be called.
 */

void MakeFileNames(char *ifile, char **gtrFileName, char **cdtFileName, char **atrFileName){

  char* prefix;

  prefix=GetFilePrefix(ifile);

  *gtrFileName=malloc((strlen(prefix)+4)*sizeof(char));
  *cdtFileName=malloc((strlen(prefix)+4)*sizeof(char));
  *atrFileName=malloc((strlen(prefix)+4)*sizeof(char));
  if(*gtrFileName==NULL||*cdtFileName==NULL||*atrFileName==NULL)Error("Not enough memory for filenames");
  strcpy(*gtrFileName, prefix);
  strcpy(*cdtFileName, prefix);
  strcpy(*atrFileName, prefix);
  strcpy(*gtrFileName+strlen(prefix), "gtr\0");
  strcpy(*cdtFileName+strlen(prefix), "cdt\0");
  strcpy(*atrFileName+strlen(prefix), "atr\0");

  free(prefix);

}

/*
 * Function : GetFilePrefix
 * Usage : prefix=GetFilePrefix(ifile)
 * -----------------------------------
 * This function returns the prefix to a filename, which
 * is all characters up to the last '.' character, or if
 * one is not encountered, then all characters.  If a unique
 * identifier was passed in, via the -u option, then the directory
 * path, plus the UID will be returned instead.
 */

char *GetFilePrefix(char *ifile){

  char* prefix;
  int letter=0;
  int last=0;
  int seen=0;
  int dirLet=-1;

  while (ifile[letter]!='\0'){
    if (ifile[letter]=='.'){
      last=letter;
      seen=1;
    }else if (ifile[letter]=='/'){
      seen=0;
      if (gUID) dirLet=letter; /* remember the directory path */
    }
    letter++;
    if (letter==1024) Error("The name of your input file is longer than 1024 characters");
  }



  if (seen && !gUID){ /* saw a period */
    prefix=malloc((last+2)*sizeof(char));
    if (prefix==NULL) Error ("Not enough room for prefix\n");
    strncpy(prefix, ifile, last+1);
    prefix[last+1]='\0';
  }else if (!gUID){ /* no period */
    prefix=malloc((letter+2)*sizeof(char));
    if (prefix==NULL) Error ("Not enough room for prefix\n");
    strcpy(prefix, ifile);
    prefix[letter]='.';
    prefix[letter+1]='\0';
  }else{ /* a UID was passed in */
    prefix=malloc((dirLet+strlen(gPrefix)+3)*sizeof(char));
    if (dirLet>=0) {
      strncpy(prefix, ifile, dirLet+1);
      prefix[dirLet+1]='\0';
      strcat(prefix, gPrefix);
    }else{
      strcpy(prefix, gPrefix);
    }
    strcat(prefix, ".");
    prefix[dirLet+2+strlen(gPrefix)]='\0';
  }

  return (prefix);

}

/*
 * Function: OpenOutFile
 * Usage: outfile=OpenOutFile("outfile.txt")
 * -----------------------------------------
 * This functions attempts to open a file using the name
 * passed into it, and reports an error if it fails, otherwise
 * returns a file handle for writing.
 */

FILE* OpenOutFile(char *ofile){

  int descriptor;
  FILE *ostream;
  struct stat output;

  CheckOutputPath(ofile);
  descriptor=open(ofile, O_WRONLY|O_CREAT|O_NONBLOCK|(gForce ? 0 : O_EXCL), 0666);
  if (descriptor<0){
    if (!gForce && errno==EEXIST)
      Error("Output already exists: %s. Use --force to replace it.", ofile);
    Error("Cannot open output file %s: %s", ofile, strerror(errno));
  }
  if (fstat(descriptor, &output)!=0 || !S_ISREG(output.st_mode))
    Error("Expected a regular output file: %s", ofile);
  CheckOutputIdentity(ofile, &output);
  if (gForce && ftruncate(descriptor, 0)!=0)
    Error("Cannot truncate output file %s: %s", ofile, strerror(errno));
  ostream=fdopen(descriptor, "w");
  if (!ostream) Error("Cannot open output stream %s: %s", ofile, strerror(errno));
  return (ostream);
}

/*
 * Function: OpenForAppend
 * Usage: outfile=OpenForAppend("outfile.txt")
 * -----------------------------------------
 * This functions attempts to open a file for appending using the name
 * passed into it, and reports an error if it fails, otherwise
 * returns a file handle for appending.
 */

FILE* OpenForAppend(char *ofile){

  FILE *ostream;

  CheckOutputPath(ofile);
  if ((ostream = fopen(ofile, "a")) == NULL){ /* Open the file OK? */
    Error("\nError opening output file: %s\n", ofile);		/* NO, say so */
  } /* end if */
  return (ostream);
}

void CloseOutputFile(FILE *stream, const char *path){
  int writeFailed=ferror(stream);
  if (fclose(stream)==EOF || writeFailed)
    Error("Could not write complete output file: %s", path);
}

static void SkipOptionalLF(FILE *stream){
  int next=fgetc(stream);
  if (next!='\n' && next!=EOF) ungetc(next, stream);
}

typedef struct {
  char *text;
  size_t capacity;
} PclLine;

static bool ReadPclLine(FILE *stream, PclLine *line){
  size_t length=0, fieldLength=0;
  int byte;
  while ((byte=fgetc(stream))!=EOF && byte!='\r' && byte!='\n'){
    if (!byte) Error("NUL byte in PCL input");
    if (byte=='\t') fieldLength=0;
    else if (++fieldLength>=1024) Error("PCL field exceeds 1023 bytes");
    if (length+1>=line->capacity){
      size_t capacity=4096;
      if (line->capacity && !SizeMultiply(line->capacity, 2, &capacity))
        Error("PCL line is too large");
      char *text=realloc(line->text, capacity);
      if (!text) Error("Not enough memory for PCL line");
      line->text=text;
      line->capacity=capacity;
    }
    line->text[length++]=(char)byte;
  }
  if (ferror(stream)) Error("Error reading PCL input");
  if (byte==EOF && !length) return false;
  if (byte=='\r') SkipOptionalLF(stream);
  if (!line->text){
    line->capacity=4096;
    line->text=AllocateArray(line->capacity, 1, "PCL line");
  }
  line->text[length]='\0';
  return true;
}

static char *NextPclField(char **remaining){
  char *field=*remaining;
  if (!field) return NULL;
  char *tab=strchr(field, '\t');
  if (tab) *tab='\0';
  *remaining=tab ? tab+1 : NULL;
  return field;
}

void GetDataSize(FILE *istream, PclFormat *format, int *numExperiments, int *numLines){
  PclLine line={0};
  if (!ReadPclLine(istream, &line)) Error("Expected a PCL header");
  int columns=0, weightColumn=-1, rows=0;
  char *remaining=line.text;
  char *field;
  while ((field=NextPclField(&remaining))){
    if (strcmp(field, "GWEIGHT")==0){
      if (weightColumn>=0) Error("Duplicate GWEIGHT column");
      weightColumn=columns;
    }
    if (++columns>=INT_MAX/2) Error("Too many PCL columns");
  }
  format->hasGeneWeight=weightColumn>=0;
  format->metadataColumns=format->hasGeneWeight ? weightColumn : 2;
  *numExperiments=columns-format->metadataColumns-format->hasGeneWeight;
  if (format->metadataColumns<1 || *numExperiments<1)
    Error("Expected a PCL header with a gene identifier and at least one experiment");

  while (ReadPclLine(istream, &line)){
    if (strncmp(line.text, "EWEIGHT", 7)==0 && (line.text[7]=='\t' || line.text[7]=='\0')){
      if (format->hasExperimentWeights) Error("Duplicate EWEIGHT row");
      format->hasExperimentWeights=true;
      format->annotationRows=rows;
    }
    if (++rows>=INT_MAX/2) Error("Too many PCL rows");
  }
  free(line.text);
  *numLines=rows-format->annotationRows-format->hasExperimentWeights;
  if (*numLines<1) Error("Expected at least one gene");
}

/*
 * Function: DoMemoryAllocation
 * Usage: DoMemoryAllocation(&eWeights, numExperiments, &experimentNames, &cluster, &dataMatrix, &matrixWidth, x, y);
 * -------------------------------------------------------------------------------------------------------------------
 * This function does the DMA that is needed for all the data structures that are required,
 * including the dataMatrix, the experiment names, and the nameRecs.
 */

void *AllocateArray(size_t count, size_t itemSize, const char *purpose){
  size_t bytes;
  if (!SizeMultiply(count, itemSize, &bytes)) Error("Allocation is too large: %s", purpose);
  void *array=malloc(bytes);
  if (!array) Error("Not enough memory for %s", purpose);
  return array;
}

float *AllocateExpressionMatrix(size_t rows, size_t width){
  size_t cells;
  if (!SizeMultiply(rows, width, &cells) || cells>INT_MAX)
    Error("Expression matrix is too large");
  return AllocateArray(cells, sizeof(float), "expression matrix");
}

nameRec *AllocateNameRecords(size_t count){
  nameRec *records=AllocateArray(count, sizeof *records, "name records");
  size_t index;
  for (index=0; index<count; ++index) InitializeArray(&records[index]);
  return records;
}

void DoMemoryAllocation(float **eWeights, int numExperiments, char ***experimentNames,
			clusterRec *cluster, float **dataMatrix, int *matrixWidth, int x, int y){

  size_t rows=(size_t)cluster->numGenes;
  bool clusterArrays=!gPartition && gShouldClusterExperiments;
  size_t width=clusterArrays ? 2*(size_t)numExperiments-1 : (size_t)numExperiments;
  size_t nameCount=rows;
  if (!gPartition){
    rows=2*rows-1;
    nameCount=clusterArrays && width>rows ? width : rows;
  }else{
    size_t extraRows=(size_t)x;
    if (gPartition==1 &&
        (!SizeMultiply(extraRows, (size_t)y, &extraRows) || !SizeAdd(extraRows, 1, &extraRows)))
      Error("SOM dimensions are too large");
    if (!SizeAdd(rows, extraRows, &rows)) Error("Expression matrix is too large");
  }
  *dataMatrix=AllocateExpressionMatrix(rows, width);
  *matrixWidth=(int)width;
  *eWeights=AllocateArray((size_t)numExperiments, sizeof **eWeights, "experiment weights");
  *experimentNames=AllocateArray((size_t)numExperiments, sizeof **experimentNames, "experiment names");
  cluster->genes=AllocateNameRecords(nameCount);
  cluster->geneAnnotations=AllocateGeneAnnotations(cluster->format, cluster->numGenes);

}

static char *RequirePclField(char **remaining, int row){
  char *field=NextPclField(remaining);
  if (!field) Error("Too few fields on PCL line %d", row);
  return field;
}

static char *StartPclRow(FILE *stream, PclLine *line, int row){
  if (!ReadPclLine(stream, line)) Error("Missing PCL line %d", row);
  return line->text;
}

static void FinishPclRow(const char *remaining, int row){
  if (remaining) Error("Too many fields on PCL line %d", row);
}

static char *CopyPclField(const char *field){
  char *copy=strdup(field);
  if (!copy) Error("Not enough memory for PCL text");
  return copy;
}

static char *ReadPclHeading(char **remaining){
  char *field=RequirePclField(remaining, 1);
  if (!*field) Error("Empty column heading in PCL header");
  return CopyPclField(field);
}

static float ReadPclWeight(char *field, const char *axis){
  double weight=StringToReal(field);
  if (weight<0) Error("%s weights must be nonnegative", axis);
  return (float)weight;
}

void ReadInData(FILE *istream, PclFormat *format, clusterRec *cluster, int numExperiments,
    float *eWeights, char **experimentNames, float *dataMatrix, int matrixWidth){
  PclLine line={0};
  int row=1, metadata=format->metadataColumns, extras=metadata>2 ? metadata-2 : 0;
  int inputColumns=metadata+format->hasGeneWeight+numExperiments;
  printf("Reading Data...\n");
  fflush(stdout);

  char *remaining=StartPclRow(istream, &line, row);
  cluster->uid=ReadPclHeading(&remaining);
  if (metadata>1) cluster->name=ReadPclHeading(&remaining);
  if (extras) format->extraHeaders=AllocateArray(extras, sizeof *format->extraHeaders, "annotation headings");
  for (int column=0; column<extras; ++column)
    format->extraHeaders[column]=ReadPclHeading(&remaining);
  if (format->hasGeneWeight) RequirePclField(&remaining, row);
  for (int column=0; column<numExperiments; ++column)
    experimentNames[column]=ReadPclHeading(&remaining);
  FinishPclRow(remaining, row);

  if (format->annotationRows)
    format->annotations=AllocateArray(format->annotationRows, sizeof *format->annotations, "annotation rows");
  for (int annotation=0; annotation<format->annotationRows; ++annotation){
    remaining=StartPclRow(istream, &line, ++row);
    char **fields=AllocateArray(inputColumns, sizeof *fields, "experiment annotation");
    for (int column=0; column<inputColumns; ++column){
      const char *field=RequirePclField(&remaining, row);
      if (!column && !*field) Error("Missing annotation heading on PCL line %d", row);
      fields[column]=CopyPclField(field);
    }
    FinishPclRow(remaining, row);
    format->annotations[annotation]=fields;
  }

  if (format->hasExperimentWeights){
    remaining=StartPclRow(istream, &line, ++row);
    for (int column=0; column<inputColumns-numExperiments; ++column)
      RequirePclField(&remaining, row);
    for (int column=0; column<numExperiments; ++column)
      eWeights[column]=ReadPclWeight(RequirePclField(&remaining, row), "Experiment");
    FinishPclRow(remaining, row);
  }else{
    for (int column=0; column<numExperiments; ++column) eWeights[column]=1;
  }

  for (int index=0; index<cluster->numGenes; ++index){
    remaining=StartPclRow(istream, &line, ++row);
    nameRec *gene=&cluster->genes[index];
    const char *id=RequirePclField(&remaining, row);
    if (!*id) Error("Missing gene identifier on PCL line %d", row);
    gene->orf=CopyPclField(id);
    if (metadata>1){
      const char *name=RequirePclField(&remaining, row);
      if (*name) gene->name=CopyPclField(name);
    }
    if (extras){
      char **fields=AllocateArray(extras, sizeof *fields, "gene annotation");
      for (int column=0; column<extras; ++column)
        fields[column]=CopyPclField(RequirePclField(&remaining, row));
      cluster->geneAnnotations[index]=fields;
    }
    gene->rowWeight=format->hasGeneWeight ? ReadPclWeight(RequirePclField(&remaining, row), "Gene") : 1;
    float *values=dataMatrix+index*matrixWidth;
    for (int column=0; column<numExperiments; ++column){
      char *field=RequirePclField(&remaining, row);
      values[column]=*field ? (float)StringToReal(field) : MissingValue();
    }
    FinishPclRow(remaining, row);
  }
  free(line.text);
  printf("Done reading data...\n");
  fflush(stdout);
}

char ***AllocateGeneAnnotations(const PclFormat *format, int numGenes){
  if (format->metadataColumns<=2) return NULL;
  return AllocateArray(numGenes, sizeof(char **), "gene annotation rows");
}

char **CopyGeneAnnotations(const PclFormat *format, char **annotations){
  int count=format->metadataColumns-2;
  char **copy=AllocateArray(count, sizeof *copy, "gene annotation");
  for (int column=0; column<count; ++column)
    copy[column]=CopyPclField(annotations[column]);
  return copy;
}

static void FreePclFields(char **fields, int count){
  for (int index=0; index<count; ++index) free(fields[index]);
  free(fields);
}

void FreeGeneAnnotation(const PclFormat *format, char **annotation){
  FreePclFields(annotation, format->metadataColumns-2);
}

void FreePclFormat(PclFormat *format, int numExperiments){
  int inputColumns=format->metadataColumns+format->hasGeneWeight+numExperiments;
  if (format->extraHeaders) FreePclFields(format->extraHeaders, format->metadataColumns-2);
  for (int index=0; index<format->annotationRows; ++index)
    FreePclFields(format->annotations[index], inputColumns);
  free(format->annotations);
}

/*
 * Function: InitializeArray
 * Usage: InitializeArray(&(names[count]));
 * ----------------------------------------
 * This simply initializes the fields of each nameRec to be zero or NULL
 */

void InitializeArray(nameRec *names){
  names->orf=NULL;
  names->name=NULL;
  names->rowWeight=0;
  names->joined=0;
  names->numCorrelations=0;
  names->last=NULL;
  names->first=NULL;
}

/*
 * Function: StringToReal
 * Usage: s=StringToReal(buffer)
 * ---------------------------
 * This function converts a string representing a real number
 * into its corresponding value.  If the string is not a legal
 * floating point number, or it contains extraneous characters,
 * StringToReal signals an Error condition.  This code was taken
 * from Eric Roberts' book "The Art and Science of C".
 */

double StringToReal(char *s){

  double result;
  char dummy;

  if (s==NULL) Error("NULL string passed to StringToReal");
  if (sscanf(s, " %lg %c", &result, &dummy) !=1){
    Error("StringToReal called on illegal number %s", s);
  }
  if (!(result>=-FLT_MAX && result<=FLT_MAX)) Error("Number outside finite float range: %s", s);
  return (result);

}

/*
 * Function: FreeCluster
 * Usage: FreeCluster(cluster)
 * ---------------------------------
 * This function frees the memory associated with a particular dataset,
 * including all ORF and genes names.
 */

void FreeGeneRecords(nameRec *genes, int count){
  int counter;

  for (counter=0; counter<count; counter++){
    free(genes[counter].orf);
    free(genes[counter].name);
  }
  free(genes);
}

void FreeCluster(clusterRec *cluster){
  FreeGeneRecords(cluster->genes, cluster->numGenes);
  if (cluster->geneAnnotations){
    for (int index=0; index<cluster->numGenes; ++index)
      FreeGeneAnnotation(cluster->format, cluster->geneAnnotations[index]);
    free(cluster->geneAnnotations);
  }
  free (cluster->uid);
  free (cluster->name);
}

/*
 * Function: PrintCDTFile
 * Usage: PrintCDTFile(&cluster, dataMatrix, numExperiments, nodeRecArray, experimentNames, experimentOrder)
 * -----------------------------------------------------------------------------
 * This simple function opens ahandle to the outfile, and then calls the print leaves
 * function to print out all the necessary data.  The order in which a gene's data is
 * printed is determined by the array experiment order.  The defaults values for
 * experimentOrder dictate hat the data is printed in the same order in which it was read,
 * however this order can be changed when experiments are clustered.
 */

void PrintCDTFile(clusterRec *cluster, float *dataMatrix, int numExperiments, nodeRec *nodeRecArray, char **experimentNames,
		  int *experimentOrder, char *cdtFileName, int matrixWidth, int experimentsWereClustered,
		  const float *experimentWeights){

  FILE *outfile;
  int i;

  printf("Outputting cdt file\n");
  fflush(stdout);

  outfile=OpenOutFile(cdtFileName);

  PrintPclHeaders(outfile, "GID", numExperiments, experimentNames, cluster,
                  experimentWeights, experimentOrder, experimentsWereClustered);

  if (gShouldClusterGenes){

    PrintLeaves(&(nodeRecArray[cluster->numGenes-2]), numExperiments, dataMatrix, cluster, outfile,  experimentOrder, matrixWidth);

  }else{

    for (i=0; i<cluster->numGenes; i++){

      PrintLeaf(i, numExperiments, dataMatrix, cluster, outfile, experimentOrder, matrixWidth);

    }

  }



  CloseOutputFile(outfile, cdtFileName);

  printf("Done outputting\n");
  fflush(stdout);

}

static void PrintMetadataPadding(FILE *outfile, int metadataColumns){
  for (int column=0; column<=metadataColumns; ++column) fputc('\t', outfile);
}

void PrintPclHeaders(FILE *outfile, const char *idHeader, int numExperiments,
    char **experimentNames, const clusterRec *cluster, const float *weights,
    const int *order, bool arrayIds){
  const PclFormat *format=cluster->format;
  int metadata=format->metadataColumns;
  int inputDataColumn=metadata+format->hasGeneWeight;

  fprintf(outfile, "%s\t%s", idHeader, cluster->uid);
  if (metadata>1) fprintf(outfile, "\t%s", cluster->name);
  for (int column=2; column<metadata; ++column)
    fprintf(outfile, "\t%s", format->extraHeaders[column-2]);
  fputs("\tGWEIGHT", outfile);
  for (int column=0; column<numExperiments; ++column)
    fprintf(outfile, "\t%s", experimentNames[order ? order[column] : column]);
  fputc('\n', outfile);

  if (arrayIds){
    fputs("AID", outfile);
    PrintMetadataPadding(outfile, metadata);
    for (int column=0; column<numExperiments; ++column)
      fprintf(outfile, "\tARRY%dX", order[column]);
    fputc('\n', outfile);
  }

  for (int row=0; row<format->annotationRows; ++row){
    char **fields=format->annotations[row];
    fprintf(outfile, "%s\t", fields[0]);
    for (int column=1; column<inputDataColumn; ++column)
      fprintf(outfile, "\t%s", fields[column]);
    if (!format->hasGeneWeight) fputc('\t', outfile);
    for (int column=0; column<numExperiments; ++column)
      fprintf(outfile, "\t%s", fields[inputDataColumn+(order ? order[column] : column)]);
    fputc('\n', outfile);
  }

  int column=0;
  while (column<numExperiments && weights[column]==1) ++column;
  if (column<numExperiments || format->annotationRows){
    fputs("EWEIGHT", outfile);
    PrintMetadataPadding(outfile, metadata);
    for (column=0; column<numExperiments; ++column)
      fprintf(outfile, "\t%.9g", weights[order ? order[column] : column]);
    fputc('\n', outfile);
  }
}

void PrintGeneMetadata(FILE *outfile, const clusterRec *cluster, int geneNumber){
  const nameRec *gene=&cluster->genes[geneNumber];
  int metadata=cluster->format->metadataColumns;
  fprintf(outfile, "\t%s", gene->orf ? gene->orf : "");
  if (metadata>1) fprintf(outfile, "\t%s", gene->name ? gene->name : "");
  for (int column=2; column<metadata; ++column)
    fprintf(outfile, "\t%s", cluster->geneAnnotations[geneNumber][column-2]);
  fprintf(outfile, "\t%.9g", gene->rowWeight);
}

/*
 * Function: PrintLeaves
 * Usage: PrintLeaves(&(nodeRecArray[cluster->numGenes-2]), numExperiments, dataMatrix, cluster, outfile,  experimentOrder)
 * ----------------------------------------------------------------------------------------------------
 * This function recursively steps through every node of the tree.
 * When it finds a leaf it calls the Print leaf function, to output the
 * relevant data to the .cdt file.
 */

void PrintLeaves(nodeRec *tree, int numExperiments, float *dataMatrix, clusterRec *cluster, FILE *outfile, int * experimentOrder, int matrixWidth){

  if(IsLeaf(tree)){
    PrintLeaf(tree->leafIndex, numExperiments, dataMatrix, cluster, outfile, experimentOrder, matrixWidth);
  }else{
    PrintLeaves(tree->right, numExperiments, dataMatrix, cluster, outfile,  experimentOrder, matrixWidth);
    PrintLeaves(tree->left, numExperiments, dataMatrix, cluster, outfile,  experimentOrder, matrixWidth);
  }

}

/*
 * Function: PrintLeaf
 * Usage: PrintLeaf(tree->leafIndex, numExperiments, dataMatrix, cluster, outfile,  experimentOrder)
 * ----------------------------------------------------------------------------
 * This function prints out the gene number, the orf and SGD name, the row weight,
 * and then the experimental
 * data for a single gene, at a leaf in the tree.
 */

void PrintLeaf(int geneNumber, int numExperiments, float *dataMatrix, clusterRec *cluster, FILE *outfile, int *experimentOrder, int matrixWidth){

  int column;
  fprintf(outfile, "GENE%dX", geneNumber);
  PrintGeneMetadata(outfile, cluster, geneNumber);

  for (column=0; column<numExperiments; column++){

    if (!IsMissingValue(dataMatrix[geneNumber*matrixWidth+experimentOrder[column]])){
      fprintf(outfile, "\t%.2f", dataMatrix[geneNumber*matrixWidth+experimentOrder[column]]);
    }else{
      fprintf(outfile, "\t");
    }
  }

  fprintf(outfile, "\n");

}

/* Function: FreeExperimentNames
 * Usage: FreeExperimentNames(experimentNames, numExperiments)
 * --------------------------------------------------------------
 * This function frees the storage associated with keeping track of the experiment names
 */

void FreeExperimentNames(char **experimentNames, int numExperiments){
  int i;

  for (i=0; i<numExperiments; i++){
    free (experimentNames[i]);
  }

  free(experimentNames);

}
