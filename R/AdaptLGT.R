
AdaptLGT = function(Data,
                    DistParams=NULL,
                    ParetoRadius=NaN,
                    LowerBoundData=NaN,
                    UpperBoundData=NaN,
                    Config=NULL,
                    HotStart="Xega",
                    DisTypes=NULL){

  # V=AdaptLGT(Data);
  #
  # DESCRIPTION
  # Fit Gaussian, log-normal and t mixtures in the AdaptLGT Shiny app.
  # Contains the UI and the server code.
  #
  # INPUT
  # Data                [1:N] Numeric observations. The GUI removes nonfinite values.
  # DistParams          (Optional) NULL (default) or [1:k] named vectors, one per component.
  #                     Each vector starts with Weight, Location and Spread, followed by
  #                     family-specific fields. Use the family names listed under DisTypes.
  #                     Use only one of DistParams, Config or DisTypes.
  # ParetoRadius        (Optional) Positive Pareto radius. NaN (default) estimates it from the data.
  # LowerBoundData      (Optional) Inclusive lower limit. NaN (default) uses the sample minimum.
  # UpperBoundData      (Optional) Inclusive upper limit. NaN (default) uses the sample maximum.
  # Config              (Optional) NULL (default) or a list with DistParams and optional LowerBounds
  #                     and UpperBounds [1:k] in model order. See CreateDefaultConfig or
  #                     use the configuration returned by this function.
  # HotStart            (Optional) "Xega" (default) uses NDO with EarlyStop and local search.
  #                     "Island+Regularization" fits a component pool on GA islands.
  #                     "Regularization" fits one pool and removes low-weight components.
  #                     "BIC" selects the candidate with the lowest BIC.
  #                     "BIC+OverlapError" minimizes weighted BIC per observation plus
  #                     weighted overlap error. "None" skips the initial fit.
  #                     A supplied model or type vector overrides this setting.
  #                     The optimization button uses GA4Mixture for the displayed model.
  # DisTypes            (Optional) NULL (default) or [1:k] character vector for a fixed composition.
  #                     Repeat codes for multiple components of the same family.
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #
  # OUTPUT
  # DistParams          [1:r] Final r components in mode order (median fallback).
  # LowerBounds         [1:r] Matching named lower-bound vectors, including Weight.
  # UpperBounds         [1:r] Matching named upper-bound vectors, including Weight.
  # ParetoRadius        Pareto radius for Pareto density estimation.
  # RMS                 RMSE relative to the single Gaussian on the same Pareto density grid.
  # BayesBoundaries     [1:b] Numeric vector of b decision boundaries, possibly empty.
  #
  # NOTE: Layout follows mostly the layout of the AdaptGauss package
  #
  # Author: Luca Brinkmann 04/2024

  missingParamFlag = FALSE

  if(missing(Data)) {
    warning("Data is missing")
  }

  RequestedTypes = DisTypes
  if (!is.null(DistParams)) {
    if (!is.null(Config)) stop("Supply DistParams or Config, not both.")
    Config = list(DistParams = DistParams)
  }
  if (!is.null(Config) && !is.null(RequestedTypes))
    stop("Supply a parameter configuration or type-only DisTypes, not both.")
  if (is.null(Config) && length(RequestedTypes)) missingParamFlag = TRUE

  if(!missing(Data)){
    if(!is.vector(Data)){
      warning("Data has to be a vector, maybe use as.vector(Data)")
    }
    if(!is.numeric(Data)){
      warning("Data has to be numeric, maybe use as.numeric(Data)")
    }
  } else {
    warning("No input Data provided")
  }



  # Clean data before checkStartConfig/PDE, not after configuration checks.
  if(any(!is.finite(Data))) {
    message("Removing non-finite values in Data")
    Data = Data[is.finite(Data)]
  }
  if(length(Data) == 0) warning("Data contains no finite observations")
  # Validate scalar bounds and reject empty data after trimming.
  if(length(LowerBoundData) != 1 || !is.numeric(LowerBoundData) ||
     length(UpperBoundData) != 1 || !is.numeric(UpperBoundData))
    warning("LowerBoundData and UpperBoundData must be numeric scalars")
  if(is.na(LowerBoundData)) LowerBoundData = min(Data)
  if(is.na(UpperBoundData)) UpperBoundData = max(Data)
  Data = Data[Data >= LowerBoundData & Data <= UpperBoundData]
  if(length(Data) == 0) warning("No observations remain within the data bounds")

  outputApp=runApp(list(
    ui = fluidPage(
      use_busy_bar(color = "#01DF01", height = "15px"),
      tags$style(HTML("
    #PDE {
      height: 400px; /* Initial height */
    }
  ")),

      # Add custom JavaScript to adjust plot height on window resize
      tags$script(HTML("
    $(document).on('shiny:connected', function(event) {
      var plotOutputHeight = function() {
        var h = $(window).height() * 0.5; // Set height as 50% of window height
        $('#PDE').css('height', h + 'px');
      };
      plotOutputHeight();
      $(window).resize(plotOutputHeight);
    });
  ")),
      fluidRow(

        column(3,
               fluidRow(
                 wellPanel(
                   tags$div(class = "row",
                            uiOutput("sliderCurComponent"),
                            actionButton("AddComponentButton", "Add", icon = icon("plus-square")),
                            actionButton("DeleteComponentButton", "Delete Current",icon = icon("bitbucket")),
                            h6("Choose Distribution Type"),
                            selectInput('distrTyp',NULL,choices=c("Gauss" = "n", "Log-Normal" = "lnrs", "Log-Normal (Mirrored)" = "lnls", "t (Location-Scale)" = "t", "t (Non-Central)" = "tn"),selected='Gauss', width ="50%"),
                   )
                 )
               )
        ),
        column(2,offset = 1,
               fluidRow(
                 h5("Genetic Algorithm:"),
                 numericInput("numIterations",
                              label = h6("Nr. of Generations per Component"), value = 400),
                 actionButton("genOpt", "", icon = icon("calculator")),
                 actionButton("restore", " ", icon = icon("undo")),
                 actionButton("AutoSelect", "(Gauss)",icon = icon("robot"))
               )
        ),
        column(3,
               #wellPanel(# weights
               h6("Weights"),
               actionButton("normAll", "Normalize All", icon = icon("balance-scale")),
               actionButton("normOth", "Normalize Other", icon = icon("angle-double-down")),
               h6("Options"),
               checkboxInput("showComponents", "Show Components", TRUE),
               checkboxInput("showBayes", "Show Bayes Boundaries", FALSE),
               checkboxInput("showHist", "Show Histogram", FALSE)
               #)
        ),
        column(3,
               wellPanel(
                 h6("General"),
                 actionButton("PlotFig", "Plot Figure", icon = icon("area-chart")),
                 actionButton("RestoreBestRMS", "Restore Best RMS", icon = icon("backward")),
                 actionButton("ChiSquareAnalysis", "Chi Square Analysis"),
                 actionButton("QQPlot", "QQPlot", icon = icon("chart-line")),
                 h6("AdaptLGT:"),
                 actionButton("CloseButton", "Close", icon = icon("close")),
               )
        ),
      ),

      fluidRow(
        column(8,offset=1,
               plotOutput('PDE', width = "100%"),
               #plotOutput('PDE', width = "100%", height = "500")

        ),
        column(2, offset=1,
               wellPanel(
                 actionButton("advancedSettings", "Advanced Settings", icon = icon("cog")),
                 uiOutput("plotXlim"),
                 uiOutput("fitnessFunction"),
                 uiOutput("concurrentInit"),
                 uiOutput("popSize"),
                 uiOutput("overlapError"),
                 uiOutput("componentPenalty"),
                 uiOutput("binningMethod"),
                 #numericInput("mutationRate", label = h5("Mutation Rate"), value = 1),
                 #numericInput("crossoverRate", label = h5("Crossover Rate"), value = 1),
                 #numericInput("elitism", label = h5("elitism"), value = 1),
                 #selectInput('mutationMethod','Mutation Method',choices=c("Uniform Mutation" = "Uniform","Non Uniform" = "NonUniform", "Gaussian with Intensity" = "Focused", "E+SD Focused" = "E+SD_Focused", "Two Phased" = "Uniform+Focused"),selected="Uniform"),
                 #selectInput('selectionMethod','Selection Method',choices=c("Linear Rank" = "LinearRank","Unbiased Tournament" = "UnbiasedTournament", "Fitness Proportional" = "FitnessProportional"),selected="UnbiasedTournament"),
                 #selectInput('crossoverMethod','Crossover Method',choices=c("Single Point" = "SinglePoint","Whole Arithmetic" = "WholeArithmetic", "Local Arithmetic" = "LocalArithmetic", "Blend" = "Blend", "Gauss Crossover" = "Component", "Multi Point" = "MultiPoint"),selected="WholeArithmetic")
                 #titlePanel("Modal Dialog Example"),
               )
        )
      ),
      fluidRow(
        column(2,
               wellPanel(h5(textOutput('minOptBounds'))),
               uiOutput("minP1"),
               uiOutput("minP2"),
               uiOutput("minP3"),
               uiOutput("minWeight")
        ),
        column(6,
               uiOutput("sliderP1"),
               uiOutput("sliderP2"),
               uiOutput("sliderP3"),
               uiOutput("sliderW")
        ),

        column(2,
               uiOutput("numericP1"),
               uiOutput("numericP2"),
               uiOutput("numericP3"),
               uiOutput("numericW")
        ),

        column(2,
               wellPanel(h5(textOutput('maxOptBounds'))),
               uiOutput("maxP1"),
               uiOutput("maxP2"),
               uiOutput("maxP3"),
               uiOutput("maxWeight")
        )
      )
    ),
    server = function(input, output, session){

      data = Data

      hotStartType = HotStart
      DisTypesStart = c() # Type-only request used by the fixed-composition hot start.

      # Load input configuration of model, if given
      hasStartConfig = FALSE

      # stop only the failed operation; show its reason without closing the Shiny session.
      reportCalculationError = function(e) {
        text = paste0("Calculation cancelled: ", conditionMessage(e))
        message(text)
        shiny::showNotification(text, type = "error", duration = NULL,
                                id = "AdaptLGT-calculation-error", session = session)
        remove_modal_spinner()
        update_busy_bar(session, value = 0)
        return(NULL)
      }
      runUiCalculation = function(expr) {
        tryCatch(expr, error = reportCalculationError)
      }

      #An invalid supplied config leaves an empty, editable GUI, not a half-valid model.
      StartConfig = runUiCalculation(checkStartConfig(Config, data))
      if(!is.null(Config) && is.null(StartConfig)) {
        hotStartType = "None"
        missingParamFlag = FALSE
      }


      if (!is.null(StartConfig)) {
        DistParams = StartConfig$DistParams
        LowerBounds = StartConfig$LowerBounds
        UpperBounds = StartConfig$UpperBounds
        BestConfig = StartConfig
        hasStartConfig = TRUE
      } else {
        if (missingParamFlag) {
          hotStartType = "Fixed"
          DisTypesStart = RequestedTypes
        }
        DistParams = list()
        LowerBounds = UpperBounds = list()
        BestConfig = NULL
      }

      DistTyp = NULL
      numIterations = 400
      ParetoRadius = ParetoRadius
      nSignif = 4

      # Save a complete component configuration, never separately aligned vectors.
      SavedConfig = NULL
      numComponentsSave = NULL

      MLimit = NULL
      MonitorStopReactions = FALSE

      numComponentsBest = NULL
      curComponentBest = NULL

      RMS = 99
      numComponents = 0
      curComponent = 0
      BestRMS = Inf

      showAdvancedSettings = FALSE
      fitnessFunction = "chisquare"
      concurInit = TRUE
      popSizePerComp = 75
      rho = 0 # overlapError
      lambda = 0 # component penalty
      binningMethod = "FD"

      # Genetic Algorithm Button variables
      genOptPressed = 0
      autoSelectPressed = 0


      # reactive index for telling other elements, that they need to be updated
      reactiveIndex = 0

      message("Start Session")
      if(length(data)==0) {
        message("Error: Data could not be loaded");
        stopApp(NULL)
      }

      if(!(hotStartType %in% c("Xega", "None", "BIC", "BIC+OverlapError", "Regularization", "Fixed", "Island+Regularization"))) {
        message("Unknown HotStart. Use 'Xega', 'Island+Regularization', 'None', 'BIC', 'Regularization' or 'BIC+OverlapError'.")
        stopApp(NULL)

      }

      # Data was already cleaned and trimmed before starting the app.

      # Calculate PDE
      if (is.nan(ParetoRadius)){
        ParetoRadius=DataVisualizations::ParetoRadius(data)
        nRow=length(data)
      }
      ParetoDensityEstimationVar = DataVisualizations::ParetoDensityEstimation(data,paretoRadius=ParetoRadius);
      ParetoDensity = ParetoDensityEstimationVar$paretoDensity;
      Kernels = ParetoDensityEstimationVar$kernels;

      fdBinNr = .fdBinCount(data)
      optBinNr = fdBinNr
      breaks = seq(min(data), max(data), length.out = optBinNr + 1)

      BB = NaN # Bayes Boundary

      meanData = mean(data)
      sdData = sd(data)
      xlimit = c(min(Kernels), max(Kernels));
      ylimit = c(0,max(ParetoDensity*1.2))
      numKernels = length(Kernels)
      MDefault = signif(meanData, digits = nSignif)
      SDefault = signif(sdData, digits = nSignif)
      WDefault = 0.5
      DDefault = 3
      MLimit = signif(xlimit, digits = nSignif)
      range_data = max(data) - min(data)

      SLimit = signif(c(abs(range_data)*0.001, abs(range_data)*0.5) , digits = nSignif)
      if(SLimit[2]<SDefault) SLimit[2] = signif(SDefault*1.2, digits = nSignif)
      DLimit = c(1,50)
      if(sdData < 1) {
        ScaleTnDefault = signif(sdData/2, digits = nSignif)
        ScaleTnLimit = c(ScaleTnDefault, ScaleTnDefault)
        if(MLimit[1]<0)
          NPLimit = signif(c(MLimit[1]*(1/sdData), MLimit[2]*(1/sdData)), digits = nSignif)
        else
          NPLimit = signif(c(MLimit[1]*(sdData), MLimit[2]*(1/sdData)), digits = nSignif)
      } else {
        ScaleTnLimit = c(1,1)
        ScaleTnDefault = 1
        NPLimit = MLimit
      }
      UpdatedScaleTnLimit = FALSE

      WLimit = c(0,1)
      StepSizeM = (MLimit[2]-MLimit[1])*0.001

      guiBounds = function(Model) {
        # Bounds=guiBounds(Model);
        # DESCRIPTION / INPUT / OUTPUT
        # Build the GUI's existing named bounds for a canonical component list.
        # Bounds are in Model order; they are not independently mode-sorted.
        Low = High = Model
        for (i in seq_along(Model)) {
          Type = names(Model)[i]
          Low[[i]][c("Weight", "Location", "Spread")] = c(WLimit[1], MLimit[1], SLimit[1])
          High[[i]][c("Weight", "Location", "Spread")] = c(WLimit[2], MLimit[2], SLimit[2])
          if (Type %in% c("t", "tn")) {
            Low[[i]]["DegreesOfFreedom"] = DLimit[1]
            High[[i]]["DegreesOfFreedom"] = DLimit[2]
          }
          if (Type == "tn") {
            Low[[i]][c("Location", "Noncentrality", "Spread")] = c(0, NPLimit[1], ScaleTnLimit[1])
            High[[i]][c("Location", "Noncentrality", "Spread")] = c(0, NPLimit[2], ScaleTnLimit[2])
          }
        }
        return(list(LowerBounds = Low, UpperBounds = High))
      }

      sortGuiComponents = function(Model = DistParams) {
        # sortGuiComponents(Model=DistParams);
        # DESCRIPTION
        # Validate a candidate BEFORE committing it. Reorder complete components
        # and bounds together; preserve the selected component through its old index.
        # INPUT
        # Model Current-order candidate model, normally the edited GUI state.
        # OUTPUT
        # TRUE after an atomic update. Invalid candidates leave the old state intact.
        # DETAILS
        # These are display/model permutations, never genotype permutations.
        if (!length(Model)) return(invisible(TRUE))
        Model = ValidateDistParams(Model)
        Order = OrderDistParams(Model)
        Current = match(curComponent, Order)
        DistParams <<- Model[Order]
        LowerBounds <<- LowerBounds[Order]
        UpperBounds <<- UpperBounds[Order]
        if (!is.na(Current)) curComponent <<- Current
        if (!identical(Order, seq_along(Model))) {
          updateSliderInput(session, "curComponent", value = curComponent)
        }
        return(invisible(TRUE))
      }

      collectResult = function() {
        # Result=collectResult();
        # DESCRIPTION
        # Shared close-button/session-end result builder. Normalize only Weight,
        # then sort components and bounds together and recompute the displayed RMS.
        # OUTPUT
        # Canonical DistParams, LowerBounds, UpperBounds and the existing diagnostics.
        if (!length(DistParams)) return(list(DistParams = list(), LowerBounds = list(),
          UpperBounds = list(), ParetoRadius = ParetoRadius, RMS = NA_real_, BayesBoundaries = numeric()))
        Model = SetWeights(DistParams, GetWeights(DistParams), Normalize = TRUE)
        Order = OrderDistParams(Model)
        Model = Model[Order]
        Error = sqrt(sum((PDF4Mixture(Kernels, Model)$PDFmixture - ParetoDensity)^2)) / RMS0
        Boundaries = runUiCalculation(BayesDecisionBoundaries4Mixture(Model))
        return(list(DistParams = Model, LowerBounds = LowerBounds[Order], UpperBounds = UpperBounds[Order],
          ParetoRadius = ParetoRadius, RMS = Error, BayesBoundaries = Boundaries))
      }

      # Both curves use the same grid. The two square-root sample size factors cancel.
      RMS0 = sqrt(sum((dnorm(Kernels,meanData,sdData)-ParetoDensity)^2))

      command = reactiveValues(plot = 0, updateSlider=0, updateSliderCurComponent=0, drawSliderPW=0, drawNumeric = 0,
                               drawMinMax = 0, drawAdditionalParamsFields = 0, drawAdvancedSettings = 0, updateRMS=0, updateMinMax=0,
                               updateNumIterations = 0, updateNumComponents = 0, hotStart = 0)

      if(hasStartConfig) {
        # If we have a start model, first pretend we only have one component, draw the necessary elements and then
        # update number of components later
        numComponents = 1
        curComponent = 1
        reactiveIndex = reactiveIndex + 1
        command$drawSliderPW = reactiveIndex
        command$drawNumeric = reactiveIndex
        command$drawMinMax = reactiveIndex
        command$updateNumComponents = reactiveIndex
      } else {
        # Honour the disabled hotstart after a rejected configuration.
        if(hotStartType != "None") {
          reactiveIndex = reactiveIndex + 1
          command$hotStart = reactiveIndex
        }
        #command$drawSliderPW = reactiveIndex
        #command$drawNumeric = reactiveIndex
        #command$drawMinMax = reactiveIndex
        #command$updateNumComponents = reactiveIndex
      }


      # --------------------------- RENDER ELEMENTS -------------------- #
      output$Header = renderText({'PDE Plot of uploaded Data'})
      output$minOptBounds = renderText({
        command$updateCurComponent
        if(length(names(DistParams))>0 && !is.null(numComponents)) {
          "Min optimization bounds"
        }
      })

      output$maxOptBounds = renderText({
        command$updateCurComponent
        if(length(names(DistParams))>0 && !is.null(numComponents)) {
          "Max optimization bounds"
        }
      })

      output$sliderCurComponent = renderUI({
        command$updateCurComponent
        if(numComponents > 1) {
          label = ""
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n") {
            label = "Gaussian"
          } else if(distrTyp == "lnls") {
            label = "Log-Normal (M)"
          } else if(distrTyp == "lnrs") {
            label = "Log-Normal"
          } else if(distrTyp == "t") {
            label = "t (L+S)"
          } else if(distrTyp == "tn") {
            label = "t (NC)"
          }
          sliderInput('curComponent', paste0("Distribution No.", " (", label, ")"),ticks=FALSE,width='50%', sep="" ,min = 1, max = numComponents, value = curComponent, step= 1)

        } else {
          NULL
        }
      })

      # --------------------------- Parameter Sliders -------------------- #
      output$sliderP1 = renderUI({
        command$drawSliderPW
        if (numComponents == 1) {
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n" || distrTyp == "lnls" || distrTyp == "lnrs") {
            sliderInput("P1", h5("Location"), width='150%', min=MLimit[1], max=MLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[1L]]], step = StepSizeM)
          } else if(distrTyp == "t" || distrTyp == "tn") {
            sliderInput("P1", h5("DegreesOfFreedom"), width='150%', min=1, max=50, value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[1L]]], step = 1)
          }
        } else if(numComponents == 0) {
          NULL
        }
      })
      output$sliderP2 = renderUI({
        command$drawSliderPW
        if (numComponents == 1) {
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n" || distrTyp == "lnls" || distrTyp == "lnrs") {
            sliderInput("P2", h5("Spread"), width='150%', min=SLimit[1], max=SLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=(SLimit[2]-SLimit[1])*0.001)
          }else if(distrTyp == "t") {
            sliderInput("P2", h5("Location"), width='150%', min=MLimit[1], max=MLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=StepSizeM)
          } else if(distrTyp == "tn") {
            sliderInput("P2", h5("Noncentrality"), width='150%', min=NPLimit[1], max=NPLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=StepSizeM)
          }
        } else if(numComponents == 0) {
          NULL
        }
      })
      output$sliderP3 = renderUI({
        command$drawSliderPW
        command$drawAdditionalParamsFields

        if(numComponents >= 1)
          distrTyp = names(DistParams)[curComponent]
        else
          distrTyp = NULL

        if(numComponents >= 1 && is.null(distrTyp)) {
          NULL
        }else if (numComponents >= 1 && (distrTyp == "t" || distrTyp == "tn")) {
          if(distrTyp == "t")
            sliderInput("P3", h5("Spread"), width='150%', min=SLimit[1], max=SLimit[2], value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], step=(SLimit[2]-SLimit[1])*0.001)
          else
            sliderInput("P3", h5("Spread"), width='150%', min=LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], max=UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], step=(SLimit[2]-SLimit[1])*0.001)

        }
      })
      output$sliderW = renderUI({
        command$drawSliderPW
        if (numComponents == 1) {
          sliderInput("W", h5("Weight"), width='150%',min=WLimit[1], max=WLimit[2], value = DistParams[[1]][["Weight"]], step=0.0001)
        } else if(numComponents == 0) {
          NULL
        }
      })

      # ------------------------ Numeric Inputs ----------------------------------- #

      output$numericP1 = renderUI({
        command$drawNumeric
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n" || distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("numericP1", h5("Location"), min=MLimit[1], max=MLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[1L]]], step=StepSizeM)
          }else if(distrTyp == "t" || distrTyp == "tn") {
            numericInput("numericP1", h5("DegreesOfFreedom"), min=1, max=50, value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[1L]]], step=1)
          }
        } else if(numComponents == 0) {
          NULL
        }
      })
      output$numericP2 = renderUI({
        command$drawNumeric
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n" || distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("numericP2", h5("Spread"), min=SLimit[1], max=SLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=(SLimit[2]-SLimit[1])*0.001)
          }else if(distrTyp == "t") {
            numericInput("numericP2", h5("Location"), min=MLimit[1], max=MLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=StepSizeM)
          }else if(distrTyp == "tn") {
            numericInput("numericP2", h5("Noncentrality"), min=NPLimit[1], max=NPLimit[2], value = DistParams[[1]][[.distParameterNames(names(DistParams)[1], Encoding = TRUE)[2L]]], step=StepSizeM)
          }
        } else if(numComponents == 0) {
          NULL
        }
      })
      output$numericP3 = renderUI({
        command$drawNumeric
        command$drawAdditionalParamsFields

        if(numComponents >= 1)
          distrTyp = names(DistParams)[curComponent]
        else
          distrTyp = NULL

        if (numComponents >= 1 && (distrTyp == "t" || distrTyp == "tn")) {
          if(distrTyp == "t")
            numericInput("numericP3", h5("Spread"), min=SLimit[1], max=SLimit[2], value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], step=(SLimit[2]-SLimit[1])*0.001)
          else
            numericInput("numericP3", h5("Spread"), min=ScaleTnLimit[1], max=ScaleTnLimit[2], value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]], step=(SLimit[2]-SLimit[1])*0.001)
        } else {
          NULL
        }
      })
      output$numericW = renderUI({
        command$drawNumeric
        if (numComponents == 1){
          numericInput("numericW", h5("Weight"), min=WLimit[1], max=WLimit[2], value = DistParams[[1]][["Weight"]], step=0.0001)
        } else if(numComponents == 0) {
          NULL
        }
      })

      # -------------------- Min Max Bounds ----------------------- #
      output$minP1 = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n") {
            numericInput("minP1", label = h6("Min Mean"), value = MLimit[1])
          }else if(distrTyp == "t" || distrTyp == "tn") {
            numericInput("minP1", label = h6("Min Degrees of Freedom"), value = DLimit[1])
          }else if(distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("minP1", label = h6("Min Log-Mean"), value = MLimit[1])
          }
        } else if(numComponents == 0) {
          NULL
        }
      })

      output$maxP1 = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n") {
            numericInput("maxP1", label = h6("Max Mean"), value = MLimit[2])
          }else if(distrTyp == "t" || distrTyp == "tn") {
            numericInput("maxP1", label = h6("Max Degrees of Freedom"), value = DLimit[2])
          }else if(distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("maxP1", label = h6("Max Log-Mean"), value = MLimit[2])
          }
        } else if(numComponents == 0) {
          NULL
        }
      })

      output$minP2 = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n") {
            numericInput("minP2",label = h6("Min SD"),value = SLimit[1])
          }else if(distrTyp == "t") {
            numericInput("minP2",label = h6("Min Location"),value = MLimit[1])
          }else if(distrTyp == "tn") {
            numericInput("minP2",label = h6("Min Non-Centrality"),value = NPLimit[1])
          }else if(distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("minP2",label = h6("Min Log-SD"),value = SLimit[1])
          }
        } else if(numComponents == 0) {
          NULL
        }
      })

      output$maxP2 = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          distrTyp = names(DistParams)[curComponent]
          if(distrTyp == "n") {
            numericInput("maxP2", label = h6("Max SD"),value = SLimit[2])
          }else if(distrTyp == "t") {
            numericInput("maxP2", label = h6("Max Location"),value = MLimit[2])
          }else if(distrTyp == "tn") {
            numericInput("maxP2", label = h6("Max Centrality"),value = NPLimit[2])
          }else if(distrTyp == "lnls" || distrTyp == "lnrs") {
            numericInput("maxP2", label = h6("Max Log-SD"),value = SLimit[2])
          }
        } else if(numComponents == 0) {
          NULL
        }
      })

      output$minP3 = renderUI({
        command$drawMinMax
        command$drawAdditionalParamsFields
        if(numComponents >= 1)
          distrTyp = names(DistParams)[curComponent]
        else
          distrTyp = NULL

        if (numComponents >= 1 && (distrTyp == "t" || distrTyp == "tn")){
          if(distrTyp == "t")
            numericInput("minP3",label = h6("Min Scale"),value = SLimit[1])
          else
            numericInput("minP3",label = h6("Min Scale"),value = ScaleTnLimit[1])
        } else {
          NULL
        }
      })

      output$maxP3 = renderUI({
        command$drawMinMax
        command$drawAdditionalParamsFields
        if(numComponents >= 1)
          distrTyp = names(DistParams)[curComponent]
        else
          distrTyp = NULL

        if (numComponents >= 1 && (distrTyp == "t" || distrTyp == "tn")){
          if(distrTyp == "t")
            numericInput("maxP3", label = h6("Max Scale"),value = SLimit[2])
          else
            numericInput("maxP3", label = h6("Max Scale"),value = ScaleTnLimit[2])
        } else {
          NULL
        }
      })

      output$minWeight = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          numericInput("minWeight", label = h6("Min Weight"), value = WLimit[1])
        } else if(numComponents == 0) {
          NULL
        }

      })
      output$maxWeight = renderUI({
        command$drawMinMax
        if (numComponents == 1){
          numericInput("maxWeight", label = h6("Max Weight"),value = WLimit[2])
        } else if(numComponents == 0) {
          NULL
        }
      })


      # -------------------- Advanced Settings ----------------------- #
      output$fitnessFunction = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          #  selected must match a choice value, not its display label.
          selected = "chisquare"
          if (isTRUE(fitnessFunction %in% c("chisquare", "mae", "rmse"))) {
            selected = fitnessFunction
          }
          selectInput('fitnessFunction',h5("Fitness Function"),choices=c("Modified chi-square error" = "chisquare","MAE" = "mae", "RMSE" = "rmse"),selected=selected)#width ="50%"
        } else{
          NULL
        }
      })

      output$plotXlim = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          #"Limits of x-axis in Plot"
          sliderInput('plotXlim', h5("x-axis in Plot"),ticks=FALSE, sep="" ,min = signif(xlimit[1] - (range_data/10), digits=nSignif),
                      max = signif(xlimit[2] + (range_data/10), digits = nSignif), value = c(xlimit[1],xlimit[2]))
        } else{
          NULL
        }
      })

      output$concurrentInit = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          checkboxInput("concurrentInit", "Concurrent Initialization for GA", concurInit)
        } else{
          NULL
        }
      })


      output$popSize = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          numericInput("popSize", label = h5("Population Size per Component"), value = popSizePerComp)
        } else{
          NULL
        }
      })

      output$overlapError = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          sliderInput('overlapError', h5("Overlap Error"),ticks=FALSE, sep="" ,min = 0, max = 1, value = rho)
        } else{
          NULL
        }
      })

      output$componentPenalty = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){
          sliderInput('componentPenalty', h5("Component Penalty"),ticks=FALSE, sep="" ,min = 0, max = 1, value = lambda)
        } else{
          NULL
        }
      })

      output$binningMethod = renderUI({
        command$drawAdvancedSettings
        if (showAdvancedSettings == TRUE){

          selectInput('binningMethod', h5("Binning Method"),
                      choices = c("Freedman-Diaconis (FD)" = "FD", "RiskMin CV" = "RiskMin"),
                      selected = binningMethod)
        } else{
          NULL
        }
      })



      # -------------------- OBSERVING ELEMENTS ----------------------- #

      # -------------------- Observe advanced settings ----------------------- #
      observe({
        input$plotXlim
        if(showAdvancedSettings == TRUE) {
          xlimit <<- input$plotXlim
          reactiveIndex <<- reactiveIndex + 1
          command$plot = reactiveIndex
        }
      })

      observe({
        input$fitnessFunction
        if(showAdvancedSettings == TRUE) {
          fitnessFunction <<- input$fitnessFunction
        }
      })


      observe({
        input$popSize
        if(showAdvancedSettings == TRUE) {
          popSizePerComp <<- input$popSize
        }
      })


      observe({
        input$concurrentInit
        if(showAdvancedSettings == TRUE) {
          if(input$concurrentInit)
            concurInit <<- TRUE
          else
            concurInit <<- FALSE
        }
      })

      observe({
        input$overlapError
        if(showAdvancedSettings == TRUE) {
          rho <<- input$overlapError
        }
      })

      observe({
        input$componentPenalty
        if(showAdvancedSettings == TRUE) {
          lambda <<- input$componentPenalty
        }
      })

      observe({
        Method = input$binningMethod
        if(showAdvancedSettings == TRUE && isTRUE(Method %in% c("FD", "RiskMin"))) {
          binningMethod <<- Method
          if(binningMethod == "RiskMin") optBinNr <<- riskMinCVforBinNr(data)$mbest
          else optBinNr <<- fdBinNr
          breaks <<- seq(min(data), max(data), length.out = optBinNr + 1)
          reactiveIndex <<- reactiveIndex + 1
          command$plot = reactiveIndex
        }
      })


      observe({
        if(input$advancedSettings) {
          if(showAdvancedSettings == TRUE)
            showAdvancedSettings <<- FALSE
          else
            showAdvancedSettings <<- TRUE
        }
        reactiveIndex <<- reactiveIndex + 1
        command$drawAdvancedSettings = reactiveIndex
      })

      # This should only run a single time, if at the start a start configuration was given!
      observe({
        command$updateNumComponents
        numComponents <<- length(names(DistParams))
        reactiveIndex <<- reactiveIndex + 1
        command$plot = reactiveIndex
        command$updateCurComponent = reactiveIndex
      })

      # Update numeric input according to slider
      observe({
        updateNumericInput(session, "numericP1", value=input$P1)
        updateNumericInput(session, "numericP2", value=input$P2)
        updateNumericInput(session, "numericW", value=input$W)
        #if(length(DisTypes[curComponent] == "t") {
        updateNumericInput(session, "numericP3", value=input$P3)
        #}
      })

      # Update slider input according to numeric
      observe({
        input$numericP1
        input$numericP2
        input$numericP3
        input$numericW
        if(MonitorStopReactions==F){
          MonitorStopReactions<<-T
          if(is.numeric(input$numericP1))
            updateSliderInput(session, "P1", value=input$numericP1)
          if(is.numeric(input$numericP2))
            updateSliderInput(session, "P2", value=input$numericP2)
          # Include tn and ignore empty/non-finite inputs while controls rebuild.
          if(length(input$numericP3) == 1 && is.numeric(input$numericP3) && is.finite(input$numericP3) &&
             isTRUE(names(DistParams)[curComponent] %in% c("t", "tn")))
            updateSliderInput(session, "P3", value=input$numericP3)
          if(is.numeric(input$numericW))
            updateSliderInput(session, "W", value=input$numericW)
        }
      })

      validationTimer = reactiveTimer(500)
      observe({
        validationTimer()
        MonitorStopReactions <<- F
      })

      # normalize weights
      observe({
        if (input$normAll>0){
          sumWeight = sum(GetWeights(DistParams))
          DistParams <<- SetWeights(DistParams, GetWeights(DistParams), Normalize = TRUE)
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex
          command$updateSlider = reactiveIndex
        }
      })

      # Normalize weights of all Gaussian, except the currently selected
      observe({
        if (input$normOth>0){
          sumWeight = sum(GetWeights(DistParams))
          sumWeightOther = sumWeight-DistParams[[curComponent]][["Weight"]]
          zielSum = 1-DistParams[[curComponent]][["Weight"]]
          for (i in 1:numComponents){
            if (i!=curComponent){
              DistParams[[i]][["Weight"]] <<- DistParams[[i]][["Weight"]]/sumWeightOther*zielSum
            }
          }
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex
          command$updateSlider = reactiveIndex
        }
      })

      # Update current component
      observe({
        if (!is.null(input$curComponent)){
          curComponent <<- input$curComponent
          reactiveIndex <<- reactiveIndex+1
          command$updateCurComponent = reactiveIndex
          command$drawAdditionalParamsFields = reactiveIndex
        }
      })

      # Check the updates of the min max fields and update internal data structure accordingly
      observe({
        input$minP1
        input$maxP1
        input$minP2
        input$maxP2
        input$minP3
        input$maxP3
        input$minWeight
        input$maxWeight
        if(numComponents >= 1) {
          distrType = names(DistParams)[curComponent]
          if(!is.null(input$minP1)&&!is.na(input$minP1)) {
            if((distrType == "t" || distrType == "tn") && input$minP1 < 1) {
              message("T Distribution Degrees of Freedom is not allowed to be less than 1")
            } else {
              LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]] <<- input$minP1
            }
          }
          if(!is.null(input$maxP1)&&!is.na(input$maxP1)) {
            UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]] <<- input$maxP1
          }

          if(!is.null(input$minP2)&&!is.na(input$minP2)) {
            if(distrType == "n" && input$minP2 < 0) {
              message("Gauss Distribution Standard Deviation is not allowed to be less than 0")
            } else if((distrType == "lnls" || distrType == "lnrs") && input$minP2 < 0) {
              message("Log-Normal Distribution Standard Deviation is not allowed to be less than 0")
            } else {
              LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]] <<- input$minP2
            }
          }

          if(!is.null(input$maxP2)&&!is.na(input$maxP2)) {
            UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]] <<- input$maxP2
          }

          # Hidden/stale P3 inputs must not append a third bound to n/ln components.
          if(distrType %in% c("t", "tn") && !is.null(input$minP3)&&!is.na(input$minP3)) {
            if((distrType == "t" || distrType == "tn") && input$minP3 < 0) {
              message("T-Scale-Location Distribution Scale value is not allowed to be less than 0")
            } else {
              LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]] <<- input$minP3
            }
          }

          # Apply the same type guard to the upper third-parameter bound.
          if(distrType %in% c("t", "tn") && !is.null(input$maxP3)&&!is.na(input$maxP3)) {
            UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]] <<- input$maxP3
          }

          # Since ScaleTnLimit starts as fix value, slider ticks have to be drawn if min or max is changed (the first time)
          if(distrType == "tn" && isFALSE(UpdatedScaleTnLimit) && (UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]] != LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]])) {
            UpdatedScaleTnLimit <<- TRUE
            reactiveIndex <<- reactiveIndex + 1
            command$drawAdditionalParamsFields = reactiveIndex
          }


          if(!is.null(input$minWeight)&&!is.na(input$minWeight)) {
            if(input$minWeight < 0) {
              message("Weights are not allowed to be less then 0")
            } else {
              LowerBounds[[curComponent]][["Weight"]] <<- input$minWeight
            }
          }
          if(!is.null(input$maxWeight)&&!is.na(input$maxWeight)) {
            if(input$maxWeight > 1) {
              message("Weights are not allowed to be more then 1")
            } else {
              UpperBounds[[curComponent]][["Weight"]] <<- input$maxWeight
            }
          }

          reactiveIndex <<- reactiveIndex + 1
          command$updateSlider = reactiveIndex
        }
      })

      # Update the component slider
      observe({
        command$updateSliderCurComponent
        command$updateCurComponent
        if (numComponents>1){
          if(numComponents > 1) {
            label = ""
            distrTyp = names(DistParams)[curComponent]
            if(distrTyp == "n") {
              label = "Gaussian"
            } else if(distrTyp == "lnls") {
              label = "Log-Normal (M)"
            } else if(distrTyp == "lnrs") {
              label = "Log-Normal"
            } else if(distrTyp == "t") {
              label = "t (LS)"
            } else if(distrTyp == "tn") {
              label = "t (NC)"
            }
            label =  paste0("Distribution No. ", curComponent, " (", label, ")")
            #sliderInput('curComponent', paste0("Distribution No.", " (", label, ")"),ticks=FALSE,width='50%', sep="" ,min = 1, max = numComponents, value = curComponent, step= 1)
          }
          output$sliderCurComponent = renderUI({
            sliderInput('curComponent', h6(label), min = 1, max = numComponents, value = curComponent, step= 1)
          })
          updateSliderInput(session, "curComponent", value = curComponent)
        } else {
          output$sliderCurComponent = renderUI({
            NULL
          })
        }
      })

      # Update params according to first slider
      observe({
        if (!is.null(input$P1) && numComponents > 0){
          #  A numeric edit or stale slider value must not install df <= 0 in the live model.
          if(names(DistParams)[curComponent] %in% c("t", "tn") && (!is.finite(input$P1) || input$P1 <= 0)) {
            reportCalculationError(simpleError("Degrees of freedom must be finite and > 0; previous value retained."))
            updateSliderInput(session, "P1", value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]])
            return(invisible(NULL))
          }
          # Commit only a valid named-parameter edit; failed mode/median evaluation
          # must not corrupt the live model or detach the component from its bounds.
          Candidate = DistParams
          Field = .distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]
          Candidate[[curComponent]][[Field]] = input$P1
          Updated = runUiCalculation(sortGuiComponents(Candidate))
          if (!isTRUE(Updated)) return(invisible(NULL))
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex
        }
      })

      # Update params according to second slider
      observe({
        if (!is.null(input$P2) && numComponents > 0){
          #  Do not install a nonfinite t location/noncentrality during a numeric edit.
          if(names(DistParams)[curComponent] %in% c("t", "tn") && !is.finite(input$P2)) {
            reportCalculationError(simpleError("t location/noncentrality must be finite; previous value retained."))
            updateSliderInput(session, "P2", value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]])
            return(invisible(NULL))
          }
          # Commit only a valid named-parameter edit; failed mode/median evaluation
          # must not corrupt the live model or detach the component from its bounds.
          Candidate = DistParams
          Field = .distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]
          Candidate[[curComponent]][[Field]] = input$P2
          Updated = runUiCalculation(sortGuiComponents(Candidate))
          if (!isTRUE(Updated)) return(invisible(NULL))
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex
        }
      })

      # Update params according to third slider
      observe({
        if (!is.null(input$P3) && numComponents > 0 && (names(DistParams)[curComponent] == "t" || names(DistParams)[curComponent] == "tn")) {
          #  sigma = 0 is not a valid continuous location-scale t distribution.
          if(!is.finite(input$P3) || input$P3 <= 0) {
            reportCalculationError(simpleError("t Spread must be finite and > 0; previous value retained."))
            updateSliderInput(session, "P3", value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]])
            return(invisible(NULL))
          }
          # Commit only a valid named-parameter edit; failed mode/median evaluation
          # must not corrupt the live model or detach the component from its bounds.
          Candidate = DistParams
          Field = .distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]
          Candidate[[curComponent]][[Field]] = input$P3
          Updated = runUiCalculation(sortGuiComponents(Candidate))
          if (!isTRUE(Updated)) return(invisible(NULL))
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex
        }
      })

      # Update weights according to slider
      observe({
        if (!is.null(input$W) && numComponents > 0){
          DistParams[[curComponent]][["Weight"]] <<- input$W
          reactiveIndex <<- reactiveIndex+1
          command$plot = reactiveIndex

        }
      })

      # Update number of iterations internally
      observe({
        numIterations <<- input$numIterations
        if (numIterations<1) {
          numIterations <<- 1
        }
      })

      # Update number of iterations externally
      observe({
        command$updateNumIterations
        if(numComponents >= 1) {
          updateNumericInput(session, "numIterations", value = numIterations)
        }
      })

      # Find suitable start model on app start
      observe({
        command$hotStart
        if(command$hotStart>0) {
          # Abort this hotstart on error; retain the previous model and keep the session open.
          runUiCalculation({
          show_modal_spinner()



          data_tmp = data
          if("tn" %in% names(DistParams)) {
            q = quantile(data_tmp, c(0.15,0.85))
            IQR = q[2] - q[1]
            l = q[1] - 1.5 * IQR
            u = q[2] + 1.5 * IQR

            data_tmp = data_tmp[data_tmp > l & data_tmp < u]
          }

          # A fixed composition uses the GA. Xega supplies only the automatic starting model.
          if(hotStartType == "Xega") {
            optRes = SelectMixtureXega(data_tmp, Search = "DE_NDO_withLocalSearch", EarlyStop = TRUE)
          } else if(hotStartType == "Fixed") {
            # If noncentral t distribution is used, cap number of bins at 40, to expensive to calculate else.
            if("tn" %in% names(DistParams) && optBinNr > 40) optBinTmp = 40
            else optBinTmp = optBinNr

            optRes = GA4Mixture(data_tmp, DisTypesStart, NULL, Monitor = 100, Generations = length(DisTypesStart) * numIterations/2,
                                PopulationSize = length(DisTypesStart) * popSizePerComp, ConcurrentInit = concurInit,
                                ParetoRadiusOrPDE = ParetoDensityEstimationVar, BinningMethod = optBinTmp, Rho = 0.05, Lambda = lambda,
                                FitnessFunction = fitnessFunction, ModelSelectionFor = NULL)
          } else {

            if(length(data) > 50000) {
              data_sample = sample(data_tmp,50000)
            } else {
              data_sample = data_tmp
            }

            dipP  = diptest::dip.test(data_sample)$p.value
            # unimodal
            if(dipP>0.1) {
              skew = e1071::skewness(data)
              # not significantly skewed
              if(skew > -1 && skew < 1) {
                if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") {
                  models = list("n", "t",
                                c("t","t"),
                                c("lnls","n","lnrs"),
                                c("tn", "n", "tn"),
                                c("n", "n"),
                                c("n", "n", "n"))
                } else {
                  models = c("t", "lnls", "lnrs", "tn", "tn", "n", "n", "n")
                }
              } else {
                if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") {
                  models = list(c("tn", "n"),
                                c("n", "n"),
                                c("tn"),
                                c("lnrs","lnls"))
                  if(skew>1) {
                    models[[5]] = c("lnrs","n")
                    models[[6]] = "lnrs"
                    models[[7]] = c("lnrs","lnrs")
                  } else {
                    models[[5]] = c("lnls","n")
                    models[[6]] = "lnls"
                    models[[7]] = c("lnls","lnls")
                  }
                } else {
                  models = c("lnls", "lnrs", "n", "n", "tn")
                }
              }
            } else {
              nrModes = estimateNrModesWithEM(data_sample)
              #  Exactly one mode-count branch must run; the final else is for >= 3.
              if(nrModes == 1) {
                if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") models = list("n", "t")
                else models = c("n", "t")
              } else if(nrModes == 2) {
                if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") {
                  models = list(c("n", "n"),
                                c("n", "tn"),
                                c("t", "t"),
                                c("lnls","n"),
                                c("n", "lnrs"),
                                c("lnls", "n", "lnrs"))
                } else {
                  models = c("lnls", "lnrs", "tn", "tn", "n", "n","t","t")
                }
              } else {
                if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") {
                  models = list(rep("n", nrModes),
                                c(c("tn", "tn"), rep("n", nrModes-2)),
                                c(c("lnls", "lnrs"), rep("n", nrModes-2)))
                } else {
                  models =  c(rep("n", nrModes),"t","t", "tn", "tn", "lnls", "lnrs")
                }
              }
            }


            if(hotStartType == "BIC" || hotStartType == "BIC+OverlapError") {
              if(hotStartType == "BIC") {
                rhoHotStart = 0
              } else {
                rhoHotStart = 0.05
              }

              optRes = GA4Mixture(data_tmp, NULL, Monitor = 101, Generations = 300,
                                  PopulationSize = 75, ConcurrentInit = TRUE,
                                  ParetoRadiusOrPDE = ParetoDensityEstimationVar, BinningMethod = optBinNr,
                                  FitnessFunction = fitnessFunction, Rho = rhoHotStart, Lambda = 0,
                                  ModelSelectionFor = models)
            } else if(hotStartType == "Island+Regularization") {
              optRes = GA4MixtureIslands(data_tmp, DisTypes = c("n", "n", "n", "n", "lnls", "lnls" ,"lnrs", "lnrs", "t", "t"), Monitor = 103, Generations = 900, PopulationSize = 1400, NrIslands = 4, LambdaStart = 0.1, LambdaEnd = 0.05, SelectionMethod = "FitnessSharingTournament", Rho = 0, MigrationIter = 200, Debugging = FALSE)
            } else {
              optBinNrTmp = optBinNr

              baseModel = c("lnls", "lnls", "lnrs", "lnrs", "n", "n", "n", "t", "t") # Exclude noncentral t to limit evaluation cost.

              optRes = GA4Mixture(data_tmp,
                             baseModel,
                             Monitor = 100,
                             SelectionMethod="FitnessSharingTournament",
                             MutationMethod="Uniform+Focused",
                             PopulationSize=900, #900 is preferred if not to slow
                             MutationRate=0.8,
                             CrossoverRate=0.3,# No Crossover leads to less comps
                             Generations=600, #600 is preferred if not to slow
                             FitnessFunction = fitnessFunction,
                             BinningMethod = optBinNrTmp,
                             ConcurrentInit = F,
                             Rho = 0,
                             Lambda = 0.05,
                             ParetoRadiusOrPDE = ParetoDensityEstimationVar,
                             ModelSelectionFor = NULL,
                             StartPopulation = NULL)

            }
          }


          DistParams <<- optRes$DistParams
          Bounds = guiBounds(DistParams)
          LowerBounds <<- Bounds$LowerBounds
          UpperBounds <<- Bounds$UpperBounds
          numComponents <<- 1
          curComponent <<- 1
          sortGuiComponents()
          message("Optimization finished")

          # Update elements
          reactiveIndex <<- reactiveIndex+1
          command$drawNumeric = reactiveIndex
          command$drawSliderPW = reactiveIndex
          command$drawMinMax = reactiveIndex
          command$drawAdditionalParamsFields = reactiveIndex
          command$updateNumComponents = reactiveIndex
          remove_modal_spinner()
          }) # errors unwind only the current hotstart operation.
        }
      })

      # Run genetic algorithm for model fitting
      observe({
        input$AutoSelect
        input$genOpt
        #show_modal_spinner()
        if(input$genOpt>0 || input$AutoSelect>0) {
          #  Guard preparation and the fit together; do not replace a model after failure.
          runUiCalculation({
          message("Starting optimization")
          if(length(names(DistParams))>0) {
            # Save model old model, before fitting with GA
            SavedConfig <<- list(DistParams = DistParams, LowerBounds = LowerBounds, UpperBounds = UpperBounds)
            numComponentsSave <<- numComponents
          }

          if(length(names(DistParams)) > 0 && input$genOpt>genOptPressed) {
            genOptPressed <<- genOptPressed+1

            # Prepare configuration of GA
            Config = list(
              DistParams = SetWeights(DistParams, GetWeights(DistParams), Normalize = TRUE),
              LowerBounds = LowerBounds, UpperBounds = UpperBounds)

            # If noncentral t distribution is used, cap number of bins at 40, to expensive to calculate else.
            if("tn" %in% names(DistParams) && optBinNr > 40) optBinTmp = 40
            else optBinTmp = optBinNr

            # If only noncentral t distributions are used cut extreme tails, otherwise 40 bins are not enough for a good estimation of chisquare statistic
            data_tmp = data
            if("tn" %in% names(DistParams)) {
              q = quantile(data, c(0.15,0.85))
              IQR = q[2] - q[1]
              l = q[1] - 1.5 * IQR
              u = q[2] + 1.5 * IQR

              data_tmp = data[data > l & data < u]
            }

            # Run GA
            optRes = GA4Mixture(data_tmp, names(DistParams), Config, Monitor = 100, Generations = numComponents * numIterations,
                                PopulationSize = numComponents * popSizePerComp, ConcurrentInit = concurInit,
                                ParetoRadiusOrPDE = ParetoDensityEstimationVar, BinningMethod = optBinTmp, Rho = rho, Lambda = lambda,
                                FitnessFunction = fitnessFunction, ModelSelectionFor = NULL)

            message("Optimization finished")

            Kept = optRes$KeptComponentGeneblockIndices
            DistParams <<- optRes$DistParams
            LowerBounds <<- LowerBounds[Kept]
            UpperBounds <<- UpperBounds[Kept]
            # Removing exact zero optional weights remains the original GUI policy.
            if (lambda == 0) {
              Nonzero = which(GetWeights(DistParams) > 0)
              DistParams <<- DistParams[Nonzero]
              LowerBounds <<- LowerBounds[Nonzero]
              UpperBounds <<- UpperBounds[Nonzero]
            }
            numComponents <<- length(DistParams)
            curComponent <<- 1
            sortGuiComponents()
            reactiveIndex <<- reactiveIndex + 1
            command$drawAdditionalParamsFields = reactiveIndex
            command$updateCurComponent = reactiveIndex

            # Update elements
            reactiveIndex <<- reactiveIndex+1
            #command$updateCurComponent = reactiveIndex
            command$updateSliderCurComponent = reactiveIndex
            #command$drawSliderPW = reactiveIndex
            command$updateSlider = reactiveIndex
            command$plot = reactiveIndex
            #command$updateMinMax = reactiveIndex
          } else {
            autoSelectPressed <<- autoSelectPressed+1

            # Noncentral t distribution is very costly in calculation, especially for heavy tailed data, for this reason
            # the extremeties of the tails are cut away and the number of bins is capped at 50
            data_tmp = data
            optBinNrtmp = optBinNr
            if(DistTyp=="tn") {
              q = quantile(data, c(0.15,0.85))
              IQR = q[2] - q[1]
              l = q[1] - 1.5 * IQR
              u = q[2] + 1.5 * IQR

              data_tmp = data[data > l & data < u]
              if(optBinNr > 50) optBinNrtmp = 50
            }

            optRes = GA4Mixture(data_tmp, NULL, Monitor = 101, Generations = 400,
                                PopulationSize = 75, ConcurrentInit = FALSE,
                                ParetoRadiusOrPDE = ParetoDensityEstimationVar, BinningMethod = optBinNrtmp,
                                FitnessFunction = fitnessFunction, Rho = rho, Lambda = lambda,
                                ModelSelectionFor = DistTyp)

            DistParams <<- optRes$DistParams
            Bounds = guiBounds(DistParams)
            LowerBounds <<- Bounds$LowerBounds
            UpperBounds <<- Bounds$UpperBounds
            numComponents <<- 1
            curComponent <<- 1
            sortGuiComponents()

            message("Optimization finished")

            # Update elements
            reactiveIndex <<- reactiveIndex+1
            command$drawNumeric = reactiveIndex
            command$drawSliderPW = reactiveIndex
            command$drawMinMax = reactiveIndex
            command$drawAdditionalParamsFields = reactiveIndex
            command$updateNumComponents = reactiveIndex
            #command$updateSliderCurComponent = reactiveIndex
            #command$updateSlider = reactiveIndex
            #command$plot = reactiveIndex
          }
          }) #  Errors return to Shiny rather than closing the session.
        }
        #remove_modal_spinner()
      })

      # Restore model from before genetic algorithm was run
      observe({
        if (input$restore>0){
          message("AdaptLGT: Restore Previous Values")
          if (!is.null(SavedConfig)) {
            DistParams <<- SavedConfig$DistParams
            LowerBounds <<- SavedConfig$LowerBounds
            UpperBounds <<- SavedConfig$UpperBounds
            numComponents <<- numComponentsSave
            curComponent <<- 1

            reactiveIndex <<- reactiveIndex + 1
            command$updateSlider = reactiveIndex
            command$updateSliderCurComponent = reactiveIndex
            command$updateCurComponent = reactiveIndex
            command$plot = reactiveIndex
          }
        }
      })

      # Restore best model according to RMS
      observe({
        if (input$RestoreBestRMS>0){
          message("AdaptLGT: Restore model with best RMSE value")
          if (!is.null(BestConfig)) {
            DistParams <<- BestConfig$DistParams
            LowerBounds <<- BestConfig$LowerBounds
            UpperBounds <<- BestConfig$UpperBounds
            numComponents <<- numComponentsBest
            curComponent <<- 1

            reactiveIndex <<- reactiveIndex + 1
            command$updateSlider = reactiveIndex
            command$updateSliderCurComponent = reactiveIndex
            command$updateCurComponent = reactiveIndex
            command$plot = reactiveIndex
          }
        }
      })

      # Run Chisquare analysis
      observeEvent(input$ChiSquareAnalysis,{
        if(length(names(DistParams))>0) {
          #  Report a failed diagnostic without terminating its observer/session.
          runUiCalculation(ChiSquareTest4Mixture(data,DistParams,PlotIt = T))
        }
      })

      observeEvent(input$QQPlot,{
        if(length(names(DistParams))>0) {
          show_modal_spinner()
          # A failed quantile calculation cancels the plot, not the app.
          runUiCalculation(QQplot4Mixture(data, DistParams, Method = 3))
          remove_modal_spinner()
        }
      })

      # Render or update plot
      output$PDE = renderPlot({
        command$plot
        if(numComponents >= 1) {
          plot(Kernels, ParetoDensity,xlim=xlimit,ylim=ylimit, col="black", axes = FALSE, xlab = "Data", ylab = "Pareto Density Estimation", type="l", lwd=3,xaxs='i',yaxs='i')
          axis(1,xlim=xlimit,col="black",las=1)
          axis(2,ylim=ylimit,col="black",las=1)
          par(xaxs='i')
          par(yaxs='i')
          u = par("usr")
          arrows(u[1], u[3], 1.05*u[2],u[3], code = 2, xpd = TRUE,lwd=2)
          arrows(u[1], u[3], u[1], 1.1*u[4], code = 2, xpd = TRUE,lwd=2)
          par(new = TRUE)
          mixDens=0
          for (i in 1:numComponents){
            if(i==curComponent)
              compCol = "green"
            else
              compCol = "blue"


            addLowerKernels = c()
            addUpperKernels = c()
            # TODO: Using PDF4Mixtures here would be nicer for the code

            if(length(Kernels) > 3) {
              # If xlimits are beyond the data Kernels, add some extra Kernels
              if(xlimit[1] < min(Kernels))
                addLowerKernels = seq(xlimit[1], min(Kernels), by = abs(Kernels[3]-Kernels[2]))
              if(xlimit[2] > max(Kernels))
                addUpperKernels = seq(max(Kernels), xlimit[2], by = abs(Kernels[3]-Kernels[2]))
            }

            KernelsForPlotting = c(addLowerKernels, Kernels, addUpperKernels)
            compDens = .componentDistribution(KernelsForPlotting, DistParams[[i]], names(DistParams)[i], "d") * DistParams[[i]][["Weight"]]

            mixDens=mixDens+compDens

            if (input$showComponents){
              points(KernelsForPlotting, compDens,xlim=xlimit,ylim=ylimit, col=compCol, type="l", lwd=3)
              par(new = TRUE)
            }
          }

          points(KernelsForPlotting, mixDens,xlim=xlimit,ylim=ylimit, col="red", type="l", lwd=3)
          par(new = TRUE)

          mixDensForRMSE = mixDens[(length(addLowerKernels)+1):(length(addLowerKernels)+length(Kernels))]
          RMS <<- sqrt(sum((mixDensForRMSE-ParetoDensity)^2))/RMS0

          str=paste('AdaptLGT(): FMM with',"relative RMSE = ", signif(RMS, digits=nSignif))

          if (RMS<BestRMS){
            BestConfig <<- list(DistParams = DistParams, LowerBounds = LowerBounds, UpperBounds = UpperBounds)
            BestRMS <<- RMS
            numComponentsBest <<- numComponents
            curComponentBest <<- curComponent
          }
          if (numComponents>1 && sum(GetWeights(DistParams)>0)>1){
            # A failed tail search must not hang the GUI or leave stale Bayes boundaries.
            BayesBoundaries = runUiCalculation(BayesDecisionBoundaries4Mixture(DistParams))
            if (is.null(BayesBoundaries)) {
              BB <<- numeric(0)
            } else {
              BB <<- BayesBoundaries
            }
            #  No boundaries are drawn/labeled after a failed or empty search.
            if (input$showBayes && length(BB) > 0){
              #  An empty boundary set must draw no lines.
              for (i in seq_along(BB)){
                abline(v=BB[i],col="Magenta")
                par(new = TRUE)
              }
              BBText=paste(round(BB[1],digits=5-round(log(xlimit[2]-xlimit[1],10))))
              if (length(BB)>1){
                for (i in 2:length(BB)){
                  BBText=paste(BBText,", ",round(BB[i],digits=5-round(log(xlimit[2]-xlimit[1],10))))
                }
              }
              title(paste(str,", BayesBoundaries = ",BBText))

            } else {
              title(str)
            }
          }
          else{
            BB <<- NaN
            title(str)
          }
          if(input$showHist) {
            hist(data, add=TRUE, col=rgb(1,0,0,0.3), freq=FALSE, breaks = breaks)
          }
        } else {
          plot(Kernels, ParetoDensity,xlim=xlimit,ylim=ylimit, col="black", axes = FALSE, xlab = "Data", ylab = "Pareto Density Estimation", type="l", lwd=3,xaxs='i',yaxs='i')
          axis(1,xlim=xlimit,col="black",las=1)
          axis(2,ylim=ylimit,col="black",las=1)
          par(xaxs='i')
          par(yaxs='i')
          u = par("usr")
          arrows(u[1], u[3], 1.05*u[2],u[3], code = 2, xpd = TRUE,lwd=2)
          arrows(u[1], u[3], u[1], 1.1*u[4], code = 2, xpd = TRUE,lwd=2)
          par(new = TRUE)
          if(input$showHist) {
            hist(data, add=TRUE, col=rgb(1,0,0,0.3), freq=FALSE, breaks = breaks)
          }
        }
      })

      # Observe which distribution type is chosen (for adding)
      observe({
        DistTyp <<- input$distrTyp
        if(DistTyp == "n") {
          updateActionButton(session, "AutoSelect", label = "(Gauss)")
        } else if(DistTyp == "lnls") {
          updateActionButton(session, "AutoSelect", label = "(Log-Normal (M))")
        } else if(DistTyp == "lnrs") {
          updateActionButton(session, "AutoSelect", label = "(Log-Normal)")
        } else if(DistTyp == "t") {
          updateActionButton(session, "AutoSelect", label = "(t (L+S))")
        } else if(DistTyp == "tn") {
          updateActionButton(session, "AutoSelect", label = "(t (NC))")
        }
      })

      # Observe which of the existing distributions is chosen
      # Change output sliders accordingly
      observe({
        command$updateCurComponent
        command$updateSlider
        if(length(names(DistParams))>0 && !is.null(curComponent)) {

          distrType = names(DistParams)[curComponent]

          labels = c()
          if(distrType == "t") {
            labels = c("DegreesOfFreedom", "Location", "Spread")
          } else if(distrType == "tn") {
            labels = c("DegreesOfFreedom", "Noncentrality", "Spread")
          } else if(distrType == "n" || distrType == "lnls" || distrType == "lnrs") {
            labels = c("Location", "Spread")
          }

          if(distrType == "t" || distrType == "tn") stepSize = 1
          #else if(distrType == "ln") stepSize = (MLimitLog[2]-MLimitLog[1])*0.001
          else stepSize = StepSizeM
          updateSliderInput(session, "P1",
                            min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]],
                            max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]],
                            value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]],
                            label = labels[1], step = stepSize)
          updateSliderInput(session, "P2",
                            min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]],
                            max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]],
                            value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]],
                            label = labels[2])
          if(distrType == "t" || distrType == "tn") {
            updateSliderInput(session, "P3",
                              min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]],
                              max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]],
                              value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]],
                              label = labels[3])
          }
          updateNumericInput(session, "numericP1",
                             label = labels[1],
                             value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]],
                             min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]],
                             max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]])
          updateNumericInput(session, "numericP2",
                             label = labels[2],
                             value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]],
                             min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]],
                             max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]])
          if(distrType == "t" || distrType == "tn") {
            updateNumericInput(session, "numericP3",
                               label = labels[3],
                               value = DistParams[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]],
                               min = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]],
                               max = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]])
          }
          updateNumericInput(session, "minP1",
                             label = paste("min ", labels[1]),
                             value = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]])
          updateNumericInput(session, "maxP1",
                             label = paste("max ", labels[1]),
                             value = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[1L]]])
          updateNumericInput(session, "minP2",
                             label = paste("min ", labels[2]),
                             value = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]])
          updateNumericInput(session, "maxP2",
                             label = paste("max ", labels[2]),
                             value = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[2L]]])
          if(distrType == "t" || distrType == "tn") {
            updateNumericInput(session, "minP3",
                               label = paste("min ", labels[3]),
                               value = LowerBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]])
            updateNumericInput(session, "maxP3",
                               label = paste("max ", labels[3]),
                               value = UpperBounds[[curComponent]][[.distParameterNames(names(DistParams)[curComponent], Encoding = TRUE)[3L]]])
          }

          # Weights
          updateSliderInput(session, "W",
                            min = LowerBounds[[curComponent]][["Weight"]],
                            max = UpperBounds[[curComponent]][["Weight"]],
                            value = DistParams[[curComponent]][["Weight"]],
                            label = "Weight")
          updateNumericInput(session, "numericW",
                             label = "Weight",
                             value = DistParams[[curComponent]][["Weight"]],
                             min = LowerBounds[[curComponent]][["Weight"]],
                             max = UpperBounds[[curComponent]][["Weight"]])
          updateNumericInput(session, "minWeight",
                             label = "min Weight",
                             value = LowerBounds[[curComponent]][["Weight"]])
          updateNumericInput(session, "maxWeight",
                             label = "max Weight",
                             value = UpperBounds[[curComponent]][["Weight"]])

        }
      })


      # Add distribution (button)
      observe({
        if (input$AddComponentButton > 0){

          # Pressing the add button to fast in a row, will need to a endless loop of components switching
          if(MonitorStopReactions==F){
            MonitorStopReactions<<-T

            Component = c(Weight = WDefault, Location = MDefault, Spread = SDefault)
            if (DistTyp %in% c("t", "tn")) Component["DegreesOfFreedom"] = DDefault
            if (DistTyp == "tn") {
              Component["Location"] = 0
              Component["Noncentrality"] = MDefault
              Component["Spread"] = ScaleTnDefault
              UpdatedScaleTnLimit <<- FALSE
            }
            Component = Component[.distParameterNames(DistTyp)]
            NewModel = stats::setNames(list(Component), DistTyp)
            Bounds = guiBounds(NewModel)
            DistParams <<- c(DistParams, NewModel)
            LowerBounds <<- c(LowerBounds, Bounds$LowerBounds)
            UpperBounds <<- c(UpperBounds, Bounds$UpperBounds)
            if(numComponents == 0) {
              reactiveIndex <<- reactiveIndex+1
              command$drawSliderPW = reactiveIndex + 1
              command$drawNumeric = reactiveIndex + 1
              command$drawMinMax = reactiveIndex + 1
            }
            numComponents <<- numComponents+1
            curComponent <<- numComponents
            sortGuiComponents()
          }

          reactiveIndex <<- reactiveIndex+1
          command$drawAdditionalParamsFields = reactiveIndex
          command$updateSliderCurComponent = reactiveIndex
          command$updateCurComponent = reactiveIndex
          command$plot = reactiveIndex
        }
      })

      observe({

        if (input$DeleteComponentButton > 0 && numComponents>1){
          DistParams <<- DistParams[-curComponent]
          LowerBounds <<- LowerBounds[-curComponent]
          UpperBounds <<- UpperBounds[-curComponent]
          if (curComponent==numComponents){
            curComponent <<- numComponents-1
          }
          numComponents <<- numComponents-1
        }else if(input$DeleteComponentButton > 0 && numComponents==1) {
          DistParams <<- list()
          LowerBounds <<- list()
          UpperBounds <<- list()
          numComponents <<- 0
          reactiveIndex <<- reactiveIndex+1
          command$drawNumeric = reactiveIndex
          command$drawSliderPW = reactiveIndex
          command$drawMinMax = reactiveIndex
        }
        reactiveIndex <<- reactiveIndex+1
        command$drawAdditionalParamsFields = reactiveIndex
        command$updateCurComponent = reactiveIndex
        command$updateSliderCurComponent = reactiveIndex
        command$updateSlider = reactiveIndex
        command$plot = reactiveIndex
      })

      #Closing shiny app or plot figure button was pressed
      observe({
        input$CloseButton
        input$PlotFig
        old_par = par(no.readonly = TRUE)
        if (input$CloseButton+input$PlotFig > 0){
          plot(Kernels, ParetoDensity,xlim=xlimit,ylim=ylimit, col="black", axes = FALSE, xlab = "Data", ylab = "Pareto Density Estimation", type="l", lwd=3,xaxs='i',yaxs='i')
          axis(1,xlim=xlimit,col="black",las=1) #x-Achse
          axis(2,ylim=ylimit,col="black",las=1) #y-Achse
          if(numComponents >= 1) {
            par(xaxs='i')
            par(yaxs='i')
            u = par("usr")
            arrows(u[1], u[3], 1.05*u[2],u[3], code = 2, xpd = TRUE,lwd=2)
            arrows(u[1], u[3], u[1], 1.1*u[4], code = 2, xpd = TRUE,lwd=2)
            par(new = TRUE)
            mixDens=0
            for (i in 1:numComponents){
              if(i==curComponent)
                compCol = "green"
              else
                compCol = "blue"

  
              compDens = .componentDistribution(Kernels, DistParams[[i]], names(DistParams)[i], "d") * DistParams[[i]][["Weight"]]

              mixDens=mixDens+compDens

              if (input$showComponents){
                points(Kernels, compDens,xlim=xlimit,ylim=ylimit, col=compCol, type="l", lwd=3)
                par(new = TRUE)
              }
            }
            points(Kernels, mixDens,xlim=xlimit,ylim=ylimit, col="red", type="l", lwd=3)
            par(new = TRUE)
          }
          if (input$showBayes && numComponents>1){
            #  An empty boundary set must draw no lines.
            for (i in seq_along(BB)) {
              abline(v=BB[i], col="Magenta")
              par(new = TRUE)
            }
          }
          if(input$showHist) {
            hist(data, add=TRUE, col=rgb(1,0,0,0.3), freq=FALSE, breaks = breaks)
          }
          par(old_par)
        }
        if (input$CloseButton > 0) {
          Result = runUiCalculation(collectResult())
          if (!is.null(Result)) stopApp(Result)
        }
      })

      session$onSessionEnded(function() {
        Result = runUiCalculation(collectResult())
        stopApp(Result)
      })

    }
  ))
  return(outputApp)

}
