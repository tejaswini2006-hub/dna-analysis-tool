/* dna_tool.c
   DNA Analysis and Similarity Detection System in C
   Compile:
   gcc -o dna_tool dna_tool.c -lm
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_SEQ_LEN 2000
#define MAX_NAME 50
#define MAX_SEQS 100

/* ---------------------------
   Linked list for DNA samples
--------------------------- */

typedef struct DNASeq {
    int id;
    char name[MAX_NAME];
    char *seq;
    struct DNASeq *next;
} DNASeq;

DNASeq *head = NULL;
int seq_count = 0;

/* ---------------------------
   Disease linked list
--------------------------- */

typedef struct Disease {
    char *pattern;
    char *dname;
    struct Disease *next;
} Disease;

Disease *dhead = NULL;

/* ---------------------------
   Graph adjacency matrix
--------------------------- */

double adjacency[MAX_SEQS][MAX_SEQS];
int graph_n = 0;

/* ---------------------------
   Stack for palindrome detection
--------------------------- */

typedef struct Stack {
    char *data;
    int top;
    int capacity;
} Stack;

Stack *createStack(int capacity) {
    Stack *s = (Stack*)malloc(sizeof(Stack));

    s->data = (char*)malloc(capacity * sizeof(char));
    s->top = -1;
    s->capacity = capacity;

    return s;
}

void push(Stack *s, char c) {
    if (s->top + 1 < s->capacity)
        s->data[++(s->top)] = c;
}

char pop(Stack *s) {
    if (s->top >= 0)
        return s->data[(s->top)--];

    return '\0';
}

void freeStack(Stack *s) {
    free(s->data);
    free(s);
}

/* ---------------------------
   DNA validation
--------------------------- */

int validateDNA(const char *seq) {
    for (int i = 0; seq[i]; i++) {
        char c = seq[i];

        if (c == 'A' || c == 'T' || c == 'G' || c == 'C' ||
            c == 'a' || c == 't' || c == 'g' || c == 'c')
            continue;

        return 0;
    }

    return 1;
}

void uppercase(char *s) {
    for (int i = 0; s[i]; i++) {
        if (s[i] >= 'a' && s[i] <= 'z')
            s[i] -= 32;
    }
}

/* ---------------------------
   Linked list operations
--------------------------- */

DNASeq* createNode(int id, const char *name, const char *seq) {

    DNASeq *n = (DNASeq*)malloc(sizeof(DNASeq));

    n->id = id;

    strncpy(n->name, name, MAX_NAME);

    n->seq = (char*)malloc(strlen(seq) + 1);

    strcpy(n->seq, seq);

    n->next = NULL;

    return n;
}

void addSequence(const char *name, const char *seq) {

    DNASeq *n = createNode(seq_count + 1, name, seq);

    if (!head)
        head = n;

    else {
        DNASeq *t = head;

        while (t->next)
            t = t->next;

        t->next = n;
    }

    seq_count++;

    graph_n = seq_count;

    printf("Sequence added with ID %d\n", n->id);
}

DNASeq* getSeqById(int id) {

    DNASeq *t = head;

    while (t) {

        if (t->id == id)
            return t;

        t = t->next;
    }

    return NULL;
}

void listSequences() {

    DNASeq *t = head;

    if (!t) {
        printf("No sequences stored.\n");
        return;
    }

    printf("\nStored DNA Sequences:\n");

    while (t) {
        printf("ID: %d | Name: %s | Length: %lu\n",
               t->id,
               t->name,
               strlen(t->seq));

        t = t->next;
    }
}

/* ---------------------------
   Disease DB
--------------------------- */

void addDiseasePattern(const char *pattern, const char *dname) {

    Disease *n = (Disease*)malloc(sizeof(Disease));

    n->pattern = (char*)malloc(strlen(pattern) + 1);
    strcpy(n->pattern, pattern);

    n->dname = (char*)malloc(strlen(dname) + 1);
    strcpy(n->dname, dname);

    n->next = NULL;

    if (!dhead)
        dhead = n;

    else {
        Disease *t = dhead;

        while (t->next)
            t = t->next;

        t->next = n;
    }
}

void seedDiseaseDB() {

    addDiseasePattern("GTG", "Sickle Cell");
    addDiseasePattern("CTT", "CF-del");
    addDiseasePattern("CAGCAGCAG", "Huntington");
}

/* ---------------------------
   GC Content
--------------------------- */

double gcContent(const char *s) {

    int g = 0;
    int c = 0;
    int len = 0;

    for (int i = 0; s[i]; i++) {

        if (s[i] == 'G')
            g++;

        else if (s[i] == 'C')
            c++;

        len++;
    }

    if (len == 0)
        return 0;

    return ((double)(g + c) * 100.0) / len;
}

void stabilityInterpret(double gc) {

    if (gc >= 60)
        printf("DNA Stability: HIGH\n");

    else if (gc >= 40)
        printf("DNA Stability: MODERATE\n");

    else
        printf("DNA Stability: LOW\n");
}

/* ---------------------------
   Mutation detection
--------------------------- */

void detectMutations(const char *a, const char *b) {

    int la = strlen(a);
    int lb = strlen(b);

    int L = la < lb ? la : lb;

    int mutations = 0;

    for (int i = 0; i < L; i++) {

        if (a[i] != b[i]) {

            printf("Position %d: %c -> %c\n",
                   i + 1,
                   a[i],
                   b[i]);

            mutations++;
        }
    }

    if (!mutations)
        printf("No mutations found.\n");
}

/* ---------------------------
   Disease Search
--------------------------- */

void diseaseSearch(const char *seq) {

    Disease *d = dhead;

    int found = 0;

    while (d) {

        if (strstr(seq, d->pattern)) {

            printf("Disease Marker Found: %s\n",
                   d->dname);

            found = 1;
        }

        d = d->next;
    }

    if (!found)
        printf("No disease markers found.\n");
}

/* ---------------------------
   Palindrome Detection
--------------------------- */

char complement(char c) {

    if (c == 'A') return 'T';
    if (c == 'T') return 'A';
    if (c == 'G') return 'C';
    if (c == 'C') return 'G';

    return c;
}

int isPalindromeSegment(const char *seq, int i, int j) {

    int len = j - i + 1;

    Stack *s = createStack(len);

    for (int k = i; k <= j; k++)
        push(s, seq[k]);

    for (int k = i; k <= j; k++) {

        char top = pop(s);

        char comp = complement(top);

        if (comp != seq[k]) {
            freeStack(s);
            return 0;
        }
    }

    freeStack(s);

    return 1;
}

void findPalindromes(const char *seq) {

    int n = strlen(seq);

    int found = 0;

    for (int i = 0; i < n; i++) {

        for (int j = i + 3; j <= i + 12 && j < n; j++) {

            if (isPalindromeSegment(seq, i, j)) {

                printf("Palindrome at %d-%d : ",
                       i + 1,
                       j + 1);

                for (int k = i; k <= j; k++)
                    putchar(seq[k]);

                printf("\n");

                found = 1;
            }
        }
    }

    if (!found)
        printf("No palindromes found.\n");
}

/* ---------------------------
   Entropy
--------------------------- */

double calcEntropy(const char *s) {

    int counts[4] = {0};

    int total = 0;

    for (int i = 0; s[i]; i++) {

        if (s[i] == 'A') counts[0]++;
        else if (s[i] == 'T') counts[1]++;
        else if (s[i] == 'G') counts[2]++;
        else if (s[i] == 'C') counts[3]++;

        total++;
    }

    double H = 0.0;

    for (int i = 0; i < 4; i++) {

        if (counts[i] == 0)
            continue;

        double p = (double)counts[i] / total;

        H += -p * (log(p) / log(2));
    }

    return H;
}

/* ---------------------------
   LCS Similarity
--------------------------- */

int lcsLength(const char *s1, const char *s2) {

    int n = strlen(s1);
    int m = strlen(s2);

    int *prev = (int*)calloc(m + 1, sizeof(int));
    int *curr = (int*)calloc(m + 1, sizeof(int));

    for (int i = 1; i <= n; i++) {

        for (int j = 1; j <= m; j++) {

            if (s1[i - 1] == s2[j - 1])
                curr[j] = prev[j - 1] + 1;

            else
                curr[j] = prev[j] > curr[j - 1]
                          ? prev[j]
                          : curr[j - 1];
        }

        memcpy(prev, curr, (m + 1) * sizeof(int));

        memset(curr, 0, (m + 1) * sizeof(int));
    }

    int result = prev[m];

    free(prev);
    free(curr);

    return result;
}

double similarityPercent(const char *a, const char *b) {

    int l = lcsLength(a, b);

    double avg = (strlen(a) + strlen(b)) / 2.0;

    return (l / avg) * 100.0;
}

/* ---------------------------
   Graph
--------------------------- */

void buildSimilarityGraph() {

    DNASeq *arr[MAX_SEQS];

    DNASeq *t = head;

    int idx = 0;

    while (t && idx < MAX_SEQS) {

        arr[idx++] = t;

        t = t->next;
    }

    graph_n = idx;

    for (int i = 0; i < graph_n; i++) {

        for (int j = 0; j < graph_n; j++) {

            if (i == j)
                adjacency[i][j] = 100;

            else
                adjacency[i][j] =
                    similarityPercent(arr[i]->seq,
                                      arr[j]->seq);
        }
    }

    printf("Similarity graph built.\n");
}

void printGraph() {

    if (graph_n == 0) {
        printf("Graph empty.\n");
        return;
    }

    printf("\nAdjacency Matrix:\n");

    for (int i = 0; i < graph_n; i++) {

        for (int j = 0; j < graph_n; j++) {

            printf("%6.1f ",
                   adjacency[i][j]);
        }

        printf("\n");
    }
}

/* ---------------------------
   Read line
--------------------------- */

void readLine(char *buf, int size) {

    fgets(buf, size, stdin);

    int len = strlen(buf);

    if (len > 0 && buf[len - 1] == '\n')
        buf[len - 1] = '\0';
}

/* ---------------------------
   Menus
--------------------------- */

void menuAddSequence() {

    char name[MAX_NAME];
    char seq[MAX_SEQ_LEN];

    printf("Enter Name: ");
    readLine(name, MAX_NAME);

    printf("Enter DNA Sequence: ");
    readLine(seq, MAX_SEQ_LEN);

    uppercase(seq);

    if (!validateDNA(seq)) {

        printf("Invalid DNA Sequence.\n");

        return;
    }

    addSequence(name, seq);
}

void menuGC() {

    int id;

    listSequences();

    printf("Enter ID: ");

    scanf("%d", &id);
    getchar();

    DNASeq *s = getSeqById(id);

    if (!s) {
        printf("Invalid ID\n");
        return;
    }

    double gc = gcContent(s->seq);

    printf("GC Content = %.2f%%\n", gc);

    stabilityInterpret(gc);
}

/* ---------------------------
   MAIN
--------------------------- */

int main() {

    seedDiseaseDB();

    int choice;

    while (1) {

        printf("\n===== DNA TOOL =====\n");

        printf("1. Add DNA Sequence\n");
        printf("2. List Sequences\n");
        printf("3. GC Content\n");
        printf("4. Build Similarity Graph\n");
        printf("5. Print Graph\n");
        printf("0. Exit\n");

        printf("Enter choice: ");

        scanf("%d", &choice);

        getchar();

        switch (choice) {

            case 1:
                menuAddSequence();
                break;

            case 2:
                listSequences();
                break;

            case 3:
                menuGC();
                break;

            case 4:
                buildSimilarityGraph();
                break;

            case 5:
                printGraph();
                break;

            case 0:
                printf("Exiting...\n");
                return 0;

            default:
                printf("Invalid choice.\n");
        }
    }

    return 0;
}