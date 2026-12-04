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

/* Function: GetDataSize
 * Usage:GetDataSize(istream, &numExperiments, &numLines)
 * --------------------------------------------------
 * This functions parses the data file, to determine the number
 * of genes and experiments represented therein.  Because the
 * variables are passed in by address then there is no return argument.
 */

static void SkipOptionalLF(FILE *stream){
  int next=fgetc(stream);
  if (next!='\n' && next!=EOF) ungetc(next, stream);
}

void GetDataSize(FILE *istream, int *numExperiments, int *numLines){
  int byte, tabs=0, rows=0, hasBytes=0;
  while ((byte=fgetc(istream))!=EOF && byte!='\r' && byte!='\n'){
    if (!byte) Error("NUL byte in PCL input");
    if (byte=='\t' && ++tabs>INT_MAX/2) Error("Too many columns");
  }
  if (byte==EOF || tabs<3) Error("Expected a PCL header with experiment columns");
  if (byte=='\r') SkipOptionalLF(istream);
  while ((byte=fgetc(istream))!=EOF){
    if (!byte) Error("NUL byte in PCL input");
    if (byte=='\r' || byte=='\n'){
      if (++rows>=INT_MAX/2) Error("Too many rows");
      hasBytes=0;
      if (byte=='\r') SkipOptionalLF(istream);
    }else{
      hasBytes=1;
    }
  }
  if (ferror(istream)) Error("Error reading PCL input");
  rows+=hasBytes;
  if (rows<2) Error("Expected an EWEIGHT row and at least one gene");
  *numExperiments=tabs-2;
  *numLines=rows-1;
}

/*
 * Function: DoMemoryAllocation
 * Usage: DoMemoryAllocation(&eWeights, numExperiments, &experimentNames, &cluster, &dataMatrix, &matrixWidth, x, y);
 * -------------------------------------------------------------------------------------------------------------------
 * This function does the DMA that is needed for all the data structures that are required,
 * including the dataMatrix, the experiment names, and the nameRecs.
 */

void DoMemoryAllocation(float **eWeights, int numExperiments, char ***experimentNames,
			clusterRec *cluster, float **dataMatrix, int *matrixWidth, int x, int y){

  nameRec *namePtr;
  size_t rows, width;
  width=(!gPartition && gShouldClusterExperiments) ? 2*(size_t)numExperiments-1 : (size_t)numExperiments;
  if (!gPartition) rows=2*(size_t)cluster->numGenes-1;
  else if (gPartition==1) rows=(size_t)cluster->numGenes+(size_t)x*y+1;
  else rows=(size_t)cluster->numGenes+x;
  if (rows>(size_t)INT_MAX/width) Error("Expression matrix is too large");

  *eWeights=malloc(numExperiments*sizeof(float));
  if (*eWeights==NULL) Error("Not enough memory available for eWeights");

  *experimentNames=malloc(numExperiments*sizeof(char*));
  if (*experimentNames==NULL) Error ("No memory available for experimentNames");

  if (!gPartition){

    if (numExperiments >cluster->numGenes && gShouldClusterExperiments){
      (*cluster).genes=malloc((2*(numExperiments)-1) * (sizeof(nameRec)));/* allocate the memory for the name records */
    }else{
      (*cluster).genes=malloc((2*(cluster->numGenes)-1) * (sizeof(nameRec)));/* allocate the memory for the name records */
    }

  }else{

    (*cluster).genes=malloc(cluster->numGenes * (sizeof(nameRec))); /* allocate the memory for the name records */

  }

  if ((*cluster).genes==NULL) Error("No memory available for nameRecs");

  /* now initialize the genes array */

  if (!gPartition){
    if (numExperiments >cluster->numGenes && gShouldClusterExperiments){
      for (namePtr=&(cluster->genes[0]); namePtr<&(cluster->genes[2*numExperiments-1]); namePtr++){
	InitializeArray(namePtr);
      }
    }else{
      for (namePtr=&(cluster->genes[0]); namePtr<&(cluster->genes[2*cluster->numGenes-1]); namePtr++){
	InitializeArray(namePtr);
      }
    }
  }else{
    for (namePtr=&(cluster->genes[0]); namePtr<&(cluster->genes[cluster->numGenes]); namePtr++){
      InitializeArray(namePtr);
    }
  }

  /* allocate enough memory in dataMatrix to allow
   * experiments to be clustered, only if they've asked to.
   */

  *matrixWidth=(int)width;
  *dataMatrix=malloc(rows*width*sizeof(float));

  if (*dataMatrix==NULL) Error("No memory available for dataMatrix");

}

/*
 * Function: ReadInData
 * Usage: ReadInData(istream, &cluster, numExperiments, eWeights, numLines, &experimentNames, dataMatrix, matrixWidth)
 * -------------------------------------------------------------
 * This functions parses the data file, to retrieve the log transformed data.
 * it also retrieves the eWeights, that form the second line of the file.
 */

float *ReadInData(FILE *istream, clusterRec *cluster, int numExperiments, float *eWeights, char **experimentNames, float *dataMatrix, int matrixWidth){
  char buffer[1024];
  int nextbyte;
  int currCol=0;
  int letter=0;
  int dataCol=0;
  int currLine=0;

  printf("Reading Data...\n");

  fflush(stdout);

  /* parse the first line for the experiment names
   * should really consolidate code for parsing first and second lines
   * by switching again, dependent on the lineNumber, 1 or 2
   */

  while ((nextbyte=fgetc(istream))!=EOF){
    if (nextbyte=='\t'){
      buffer[letter]='\0';
      switch (++currCol){ /* depends what column we're looking at as to what we'll do */
      case 1: /* let's remember what the column heading is */
	if (letter !=0){
	  cluster->uid = malloc((letter+1)*sizeof(char));
	}else{
	  Error("Your file does not have a column heading for the first column");
	}
	if (cluster->uid == NULL) Error("Not enough memory for UID string.");
	strcpy (cluster->uid, buffer);
	letter=0;
	break;

      case 2: /* let's remember what the column heading is */
	if (letter !=0){
	  cluster->name = malloc((letter+1)*sizeof(char));
	}else{
	  Error("Your file does not have a column heading for the second column");
	}
	if (cluster->name == NULL) Error("Not enough memory for name string.");
	strcpy (cluster->name, buffer);
	letter=0;
	break;
      case 3: /* check they have a GWEIGHT column */
	if (strcmp(buffer, "GWEIGHT")) Error("The third column is not headed with GWEIGHT.");
	letter=0;
	break;
      default: /* other columns must be data columns */
	if (letter!=0){
	  experimentNames[dataCol]=malloc((letter+1)*sizeof(char));
	}else{
	  Error("An experiment is unnamed at data column %d\n", dataCol+1);
	}
	if (experimentNames[dataCol]==NULL) Error("Not enough memory for experiment name %d", dataCol+1);
	strcpy(experimentNames[dataCol], buffer);
	letter=0;
	dataCol++;
	break;
      } /* end switch */
    }else if (nextbyte=='\r' || nextbyte=='\n'){
      buffer[letter]='\0';
      if (letter!=0){
	experimentNames[dataCol]=malloc((letter+1)*sizeof(char));
      }else{
	Error("An experiment is unnamed at data column %d\n", dataCol+1);
      }
      if (experimentNames[dataCol]==NULL) Error("Not enough memory for experiment name %d", dataCol+1);
      strcpy(experimentNames[dataCol], buffer);
      if (nextbyte=='\r') SkipOptionalLF(istream);
      break;
    }else{
      if (letter>=1023) Error("An experiment name longer than 1024 bytes exists in the file on the first line.");
      buffer[letter++]=nextbyte;
    }
  }

  letter=0;
  dataCol=0;
  currCol=0;

  /* Now read in the eWeights line */
  while ((nextbyte=fgetc(istream))!=EOF){
    if (nextbyte=='\t'){
      buffer[letter]='\0';
      switch (++currCol){
      case 1:
	if (strcmp(buffer, "EWEIGHT")) Error("The second line does not begin with EWEIGHT.");
      case 2:
      case 3:
	letter=0;
	break;
      default: /* other columns must be data columns */
	if (dataCol>=numExperiments) Error("Too many experiment weights");
	eWeights[dataCol]=StringToReal(buffer);
	if (eWeights[dataCol]<0) Error("Experiment weights must be nonnegative");
	letter=0;
	dataCol++;
	break;
      } /* end switch */
    }else if (nextbyte=='\r' || nextbyte=='\n'){
        buffer[letter]='\0';
      if (dataCol!=numExperiments-1) Error("Incorrect number of experiment weights");
      eWeights[dataCol]=StringToReal(buffer);
      if (eWeights[dataCol]<0) Error("Experiment weights must be nonnegative");
      if (nextbyte=='\r') SkipOptionalLF(istream);
        break;
    }else{
      if (letter>=1023) Error("A token longer than 1024 bytes exists in the file on the second line.");
      buffer[letter++]=nextbyte;
    }
  }

  for (currLine=0; currLine<cluster->numGenes; currLine++){
    ReadOneLine(istream, dataMatrix, numExperiments, currLine, &(cluster->genes[currLine]), matrixWidth);
  }

  printf("Done reading data...\n");
  fflush(stdout);
  return (dataMatrix);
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

/* Function: ReadOneLine
 * Usage: ReadOneLine(istream, dataMatrix, &numDataPoints, numExperiments, currLine, &(names[currLine]))
 * ---------------------------------------------------
 * This function is called from ReadInData, and will parse one
 * line of data, depositing the data into dataMatrix, the space for
 * which was allocated in the ReadInData function.
 */

void ReadOneLine(FILE *istream, float *dataMatrix, int numExperiments, int currLine, nameRec *names, int matrixWidth){
  char buffer[1024];
  int currCol=0;
  int dataCol=0;
  int tabCount=0; /* if two tabs next to each other, then a null value exists */
  int nextbyte;
  int letter=0;

  /* initialize gene records */

  for (;;){
    nextbyte=fgetc(istream);
    switch (nextbyte){
    case '\t':
      tabCount++;
      if (dataCol>=numExperiments) Error("There are more columns of data than expected on data line %d.  Only %d columns were expected.\n", currLine+1, numExperiments);
      if (tabCount==2){ /* a null data point exists, or there's a missing name */
	if (currCol>2){
	  dataMatrix[currLine*matrixWidth+dataCol]=MissingValue();
	  currCol++;
	  dataCol++;
	  tabCount=1;
	  letter=0;
	  break;
	}else{
	  tabCount=0;
	}
      }
      buffer[letter]='\0';
      switch (currCol++){
      case 0: /* First column is the ORF name */
	if (letter>0){
	  names->orf=malloc((letter+1)*sizeof(char));
	  if (names->orf==NULL) Error("Not Enough Memory Available for orfs\n");
	  strcpy(names->orf, buffer);
	}else{
	  Error("Missing gene identifier on data line %d", currLine+1);
	}
	letter=0;
	break;
      case 1: /* Second column is the SGD name */
	if (letter>0){
	  names->name=malloc((letter+1)*sizeof(char));
	  if (names->name==NULL) Error("Not Enough Memory Available for names\n");
	  strcpy(names->name, buffer);
	}else{
	  /*printf("Missing Name\n");*/
	}
	letter=0;
			break;
      case 2: /* Third column is the row weight */
	names->rowWeight=(float)(StringToReal(buffer));
	if (names->rowWeight<0) Error("Gene weights must be nonnegative");
	letter=0;
	break;
      default: /* other columns must be data columns */
	dataMatrix[currLine*matrixWidth+dataCol]=(float)(StringToReal(buffer));
	letter=0;
	dataCol++;
	break;
      }
      break;
    case EOF:
    case '\r':
    case '\n':
      if (currCol<3) Error("Missing required gene columns on data line %d", currLine+1);
      if (nextbyte=='\r') SkipOptionalLF(istream);
      tabCount++;
      if (dataCol>=numExperiments) Error("There are more columns of data than expected on data line %d.  Only %d columns were expected, but %d were found.\n", currLine+1, numExperiments, dataCol+1);
      if(dataCol<numExperiments-1)Error("There are less columns of data than expected on data line %d.  %d columns were expected, but only %d were found.\n", currLine+1, numExperiments, dataCol+1);
      if (tabCount==2){ /* a null data point exists */
	dataMatrix[currLine*matrixWidth+dataCol]=MissingValue();
      }else{
	buffer[letter]='\0';
	dataMatrix[currLine*matrixWidth+dataCol]=(float)(StringToReal(buffer));
      }
      return;
      break;
    default:
      if (letter>=1023) Error("A token longer than 1024 bytes exists in the file on line %d", currLine);
      buffer[letter++]=nextbyte;
      tabCount=0;
      break;
    }
  }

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

  fprintf(outfile, "GID\t%s\t%s\tGWEIGHT", cluster->uid, cluster->name);

  for (i=0; i<numExperiments; i++){

    fprintf(outfile, "\t%s", experimentNames[experimentOrder[i]]);

  }

  fprintf(outfile, "\n");

  if (experimentsWereClustered){

    fprintf(outfile, "AID\t\t\t");

    for (i=0; i<numExperiments; i++){

      fprintf(outfile, "\tARRY%dX", experimentOrder[i]);

    }

    fprintf(outfile, "\n");

  }

  PrintExperimentWeights(outfile, numExperiments, experimentWeights, experimentOrder);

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

void PrintExperimentWeights(FILE *outfile, int numExperiments,
                            const float *weights, const int *order){
  int column=0;
  while (column<numExperiments && weights[column]==1) ++column;
  if (column==numExperiments) return;
  fputs("EWEIGHT\t\t\t", outfile);
  for (column=0; column<numExperiments; ++column)
    fprintf(outfile, "\t%.9g", weights[order ? order[column] : column]);
  fputc('\n', outfile);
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
    PrintLeaf(tree->joiningCorr, numExperiments, dataMatrix, cluster, outfile, experimentOrder, matrixWidth);
  }else{
    PrintLeaves(tree->right, numExperiments, dataMatrix, cluster, outfile,  experimentOrder, matrixWidth);
    PrintLeaves(tree->left, numExperiments, dataMatrix, cluster, outfile,  experimentOrder, matrixWidth);
  }

}

/*
 * Function: PrintLeaf
 * Usage: PrintLeaf(tree->joiningCorr, numExperiments, dataMatrix, cluster, outfile,  experimentOrder)
 * ----------------------------------------------------------------------------
 * This function prints out the gene number, the orf and SGD name, the row weight,
 * and then the experimental
 * data for a single gene, at a leaf in the tree.
 */

void PrintLeaf(int geneNumber, int numExperiments, float *dataMatrix, clusterRec *cluster, FILE *outfile, int *experimentOrder, int matrixWidth){

  int column;
  const nameRec *gene=&cluster->genes[geneNumber];
  fprintf(outfile, "GENE%dX\t%s\t%s\t%.9g", geneNumber,
      gene->orf ? gene->orf : "", gene->name ? gene->name : "", gene->rowWeight);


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
