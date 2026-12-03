#include "adaptive_orchestration.hpp"

#include <exception>
#include <iostream>
#include <string>

int main(int argc, char *argv[])
{

   orch::Config cfg; // Initialized with default settings in adaptive_orchestration
   std::string logs = "all";
   mfem::OptionsParser args(argc, argv);
   args.AddOption(&cfg.n,           "-n",  "--elements",   "Elements per side.");
   args.AddOption(&cfg.alpha,       "-a",  "--alpha",      "Feature steepness.");
   args.AddOption(&cfg.cx,          "-cx", "--cx",         "Feature centre x.");
   args.AddOption(&cfg.cy,          "-cy", "--cy",         "Feature centre y.");
   args.AddOption(&cfg.max_cycles,  "-c",  "--cycles",     "Max cycles.");
   args.AddOption(&cfg.move_tol,    "-tol","--move-tol",   "Stop tolerance on relative displacement.");
   args.AddOption(&cfg.export_visit,"-e",  "--export",     "-ne", "--no-export", "Write VisIt output.");
   args.AddOption(&logs,            "-log","--log",        "Loggers: all | none | loop,solve,monitor,mesh,checks");
   args.AddOption(&cfg.csv_path,    "-csv","--csv",        "History CSV ('' = none).");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(std::cout); return 1; }

   orch::SetLogs(cfg, logs);
   std::string reason;
   if (!orch::IsValid(cfg, reason))
   {
      std::cerr << "invalid configuration: " << reason << "\n";
      return 2;
   }

   try
   {
      orch::Simulation simulation(cfg);
      const orch::Result res = simulation.Run();
      orch::PrintHistory(res);
      orch::PrintSummary(res);
      if (!cfg.csv_path.empty()) { orch::WriteCsv(cfg.csv_path, res); }
      return res.Ok() ? 0 : 3;
   }
   catch (const std::exception &e)
   {
      std::cerr << "fatal: " << e.what() << "\n";
      return 4;
   }
}
