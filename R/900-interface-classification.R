classification_tab <- function() {
  # CLASSIFICATION MODULE ==========================================================================
  tabItem(
    tabName = "Classification",
    tabsetPanel(
      tabPanel(
        title = "Leave-one-out",
        fluidRow(
          box(
            fileInput("forPredFile", "Upload file", accept = c(".csv", ".xlsx", ".xlsm", ".xlsb", ".xls")),
            actionButton("runNaiveBayes", "Classify", icon = icon("align-justify")),
            uiOutput("downloadClassification_UI")
          ),
          tabBox(
            tabPanel(
              title = "Instructions",
              h4("Performs leave-one-out classification using a NaÏve Bayes classifier"),
              p(strong("Input file/s:"), "CSV/Excel file containing training data or merged training and test data."),
              p(strong("Expected output file:"), "Excel (.xlsx) file"),
              hr(),
              p(
                "This performs leave-one-out cross-validation
                                  of individuals with SNP data (ancestry- or phenotype- informative) using the ",
                tags$a("e1071",
                  href = "https://cran.r-project.org/web/packages/e1071/index.html",
                  target = "_blank"
                ),
                " and ",
                tags$a("caret",
                  href = "https://cran.r-project.org/web/packages/caret/index.html",
                  target = "_blank"
                ),
                " R packages. Leave-one-out trains a model using all data points except for one repeatedly across
                all observations in the dataset. The data is split such that 1 observation is used for testing and n - 1
                is used for training."
              ),
              p(
                "This tool may be used for rapid assessment of marker sets and training datasets. For
                                  more comprehensive forensic DNA inference of an individual, it is recommended to use this tool
                                  in conjunction with",
                tags$a(actionLink("topcatab", "PCA,")),
                tags$a(actionLink("tostructuretab", "STRUCTURE")), "and",
                tags$a("SNIPPER.",
                  href = "https://mathgene.usc.es/snipper/index.php",
                  target = "_blank"
                ),
                " Multiple resources are available detailing the limiation of each classification method
                                   (Cheung et al., 2016; Barash et al., 2024)."
              )
            ),
            tabPanel(
              title = "Sample Input File",
              DT::dataTableOutput("classificationRef_UI"),
              hr(),
              p(strong("Notes:"), "Types of representations recognized as 'missing data' are 'N/A', 'NA', 'N/N', 'NN', './.', '.', and empty cells.
              Missing data are standardized to 'NA' and excluded from probability calculations as based on the naiveBayes() from the e1071 package.")
            ),
            tabPanel(
              title = "Download Sample File",
              tags$ul(
                tags$a("Sample CSV file", href = "sample.csv", download = "sample.csv"),
                helpText("File consists of 56 ForenSeq aiSNP data from merged 1KGP and HGDP samples with population labels.")
              )
            )
          )
        ),
        fluidRow(
          tabBox(
            title = "Results",
            width = 12,
            tabPanel(
              title = "Prediction Table",
              uiOutput("downloadpredictionTable_UI"),
              DT::dataTableOutput("predictionTableResult")
            ),
            tabPanel(
              title = "Statistics by Population",
              uiOutput("downloadstatbyClass_UI"),
              DT::dataTableOutput("statbyClassResult")
            ),
            tabPanel(
              title = "Overall Statistics",
              uiOutput("downloadoverallStat_UI"),
              DT::dataTableOutput("overallStatResult")
            ),
            tabPanel(
              title = "Prediction by Individual",
              uiOutput("downloadpredictionList_UI"),
              DT::dataTableOutput("predictionList")
            )
          )
        )
      ),
      tabPanel(
        title = "Standard K-fold",
        fluidRow(
          box(
            fileInput("crossValFile", "Upload File", accept = c(".csv", ".xlsx", ".xlsm", ".xlsb", ".xls")),
            checkboxInput("optimizeVals", "Optimize "),
            numericInput("kValue", "Set K value for K-fold cross validation", value = 10),
            numericInput("repsValue", "Repeats or sets of folds to run", value = 1),
            actionButton("performCrossval", "Perform cross-validation", icon = icon("shuffle")),
            uiOutput("downloadAllCVResults_UI")
          ),
          tabBox(
            tabPanel(
              title = "Instructions",
              h4("Performs k-fold cross validation using a NaÏve Bayes classifier"),
              p(strong("Input file/s:"), "CSV/Excel file containing training data or merged training and test data."),
              p(
                strong("Parameters:"),
                tags$ul(
                  tags$li("Set 'optimize' to TRUE to perform grid search. Laplace values are automatically
                          set to range (0, 0.5, 1, 2) and adjust to (0.5, 1.0, 1.5). The 'usekernel' parameter used to
                          estimate the probability distribution of the predictor variables is also
                          set to (TRUE, FALSE)."),
                  tags$li("K (integer) to indicate the samples per subset. Each population should have at least
                          k number of samples."),
                  tags$li("Repeats (integer) specifies how many complete sets of folds will be ran.")
                )
              ),
              p(strong("Expected output file:"), "Excel (.xlsx) file"),
              hr(),
              p(
                "This performs K-fold cross-validation of individuals with SNP data 
                (ancestry- or phenotype- informative) using the ",
                tags$a("e1071",
                  href = "https://cran.r-project.org/web/packages/e1071/index.html",
                  target = "_blank"
                ),
                " and ",
                tags$a("caret",
                  href = "https://cran.r-project.org/web/packages/caret/index.html",
                  target = "_blank"
                ),
                " R packages. This method splits the data into k groups and trains k models, averaging the k evaluation
                scores to generate an estimate of the model's performance."
              ),
              p(
                "This tool may be used for rapid assessment of marker sets and training datasets. For
                                  more comprehensive forensic DNA inference of an individual, it is recommended to use this tool
                                  in conjunction with",
                tags$a(actionLink("topcatab", "PCA,")),
                tags$a(actionLink("tostructuretab", "STRUCTURE")), "and",
                tags$a("SNIPPER.",
                  href = "https://mathgene.usc.es/snipper/index.php",
                  target = "_blank"
                ),
                " Multiple resources are available detailing the limiation of each classification method
                                   (Cheung et al., 2016; Barash et al., 2024)."
              )
            ),
            tabPanel(
              title = "Sample Input File",
              DT::dataTableOutput("classificationRefCV_UI"),
              hr(),
              p(strong("Notes:"), "Types of representations recognized as 'missing data' are 'N/A', 'NA', 'N/N', 'NN', './.', '.', and empty cells.
              Missing data are standardized to 'NA' and excluded from probability calculations as based on the naiveBayes() from the e1071 package.")
            ),
            tabPanel(
              title = "Download Sample File",
              tags$ul(
                tags$a("Sample CSV file", href = "sample.csv", download = "sample.csv"),
                helpText("File consists of 56 ForenSeq aiSNP data from merged 1KGP and HGDP samples with population labels.")
              )
            )
          )
        ), 
        fluidRow(
          tabBox(
            title = "Results",
            width = 12,
            tabPanel(
              title = "Model Information",
              DT::dataTableOutput("modelInfoCV")
            ),
            tabPanel(
              title = "Prediction Table",
              uiOutput("downloadPredictionTableCV_UI"),
              DT::dataTableOutput("predictionTableResultCV")
            ),
            tabPanel(
              title = "Statistics by Population",
              uiOutput("downloadstatbyClassResultCV_UI"),
              DT::dataTableOutput("statbyClassResultCV")
            ),
            tabPanel(
              title = "Overall Statistics",
              uiOutput("downloadoverallStatResultCV_UI"),
              DT::dataTableOutput("statbyStatResultCV")
            ),
            tabPanel(
              title = "Prediction by Individual",
              uiOutput("downloadpredictionListCV_UI"),
              DT::dataTableOutput("predictionListCV")
            )
          )
        )
      )
    )
  )
}
