
// Zero-dependency C++17 header-only JSON emitter for kronecker_simulations.
// Emits the universal 4-bucket envelope:
//   { schema_version, run_id, status, metadata, params, metrics, timings, series }
// Unrecorded timing stages are omitted completely (no fake zeros or unused fields).

#ifndef KS_REPORT_EMITTER_HPP
#define KS_REPORT_EMITTER_HPP

#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ks
{

class ReportEmitter
{
public:
   using Clock = std::chrono::steady_clock;

   class ScopedTimerGuard
   {
   public:
      ScopedTimerGuard(ReportEmitter &emitter, std::string stage)
         : emitter_(&emitter), stage_(std::move(stage)), start_(Clock::now())
      {
      }

      ScopedTimerGuard(const ScopedTimerGuard &) = delete;
      ScopedTimerGuard &operator=(const ScopedTimerGuard &) = delete;

      ScopedTimerGuard(ScopedTimerGuard &&other) noexcept
         : emitter_(other.emitter_),
           stage_(std::move(other.stage_)),
           start_(other.start_),
           stopped_(other.stopped_)
      {
         other.stopped_ = true;
      }

      ScopedTimerGuard &operator=(ScopedTimerGuard &&) = delete;

      double Stop()
      {
         if (stopped_)
         {
            return 0.0;
         }
         stopped_ = true;
         const auto end = Clock::now();
         const double elapsed =
            std::chrono::duration<double>(end - start_).count();
         const double clamped = (elapsed < 0.0) ? 0.0 : elapsed;
         emitter_->Timing(stage_, clamped);
         return clamped;
      }

      ~ScopedTimerGuard()
      {
         if (!stopped_)
         {
            Stop();
         }
      }

   private:
      ReportEmitter *emitter_;
      std::string stage_;
      Clock::time_point start_;
      bool stopped_ = false;
   };

   explicit ReportEmitter(std::string run_id = "", std::string status = "ok")
      : run_id_(std::move(run_id)), status_(std::move(status))
   {
   }

   void SetRunId(std::string run_id) { run_id_ = std::move(run_id); }
   void SetStatus(std::string status) { status_ = std::move(status); }

   // --- Metadata bucket (non-CLI run tags) ---
   void Metadata(const std::string &key, bool value)
   {
      SetScalar(metadata_, key, Value::Bool(value));
   }
   void Metadata(const std::string &key, int value)
   {
      SetScalar(metadata_, key, Value::Int(static_cast<std::int64_t>(value)));
   }
   void Metadata(const std::string &key, std::int64_t value)
   {
      SetScalar(metadata_, key, Value::Int(value));
   }
   void Metadata(const std::string &key, double value)
   {
      SetScalar(metadata_, key, Value::Real(value));
   }
   void Metadata(const std::string &key, const std::string &value)
   {
      SetScalar(metadata_, key, Value::Str(value));
   }
   void Metadata(const std::string &key, const char *value)
   {
      SetScalar(metadata_, key, Value::Str(value ? value : ""));
   }

   // --- Params bucket (input / discretization settings) ---
   void Param(const std::string &key, bool value)
   {
      SetScalar(params_, key, Value::Bool(value));
   }
   void Param(const std::string &key, int value)
   {
      SetScalar(params_, key, Value::Int(static_cast<std::int64_t>(value)));
   }
   void Param(const std::string &key, std::int64_t value)
   {
      SetScalar(params_, key, Value::Int(value));
   }
   void Param(const std::string &key, double value)
   {
      SetScalar(params_, key, Value::Real(value));
   }
   void Param(const std::string &key, const std::string &value)
   {
      SetScalar(params_, key, Value::Str(value));
   }
   void Param(const std::string &key, const char *value)
   {
      SetScalar(params_, key, Value::Str(value ? value : ""));
   }

   // --- Metrics bucket (scalar outputs & verification errors) ---
   void Metric(const std::string &key, bool value)
   {
      SetScalar(metrics_, key, Value::Bool(value));
   }
   void Metric(const std::string &key, int value)
   {
      SetScalar(metrics_, key, Value::Int(static_cast<std::int64_t>(value)));
   }
   void Metric(const std::string &key, std::int64_t value)
   {
      SetScalar(metrics_, key, Value::Int(value));
   }
   void Metric(const std::string &key, double value)
   {
      SetScalar(metrics_, key, Value::Real(value));
   }
   void Metric(const std::string &key, const std::string &value)
   {
      SetScalar(metrics_, key, Value::Str(value));
   }
   void Metric(const std::string &key, const char *value)
   {
      SetScalar(metrics_, key, Value::Str(value ? value : ""));
   }

   // --- Timings bucket (named stage durations in seconds) ---
   void Timing(const std::string &stage, double seconds)
   {
      if (!std::isfinite(seconds) || seconds < 0.0)
      {
         throw std::invalid_argument(
            "ReportEmitter::Timing: stage '" + stage +
            "' must be finite and >= 0.");
      }
      SetTiming(stage, seconds);
   }

   ScopedTimerGuard ScopedTimer(const std::string &stage)
   {
      return ScopedTimerGuard(*this, stage);
   }

   // --- Series bucket (1D numerical traces: residuals, repeats, etc.) ---
   void Series(const std::string &name, const std::vector<double> &values)
   {
      for (std::size_t i = 0; i < values.size(); ++i)
      {
         if (!std::isfinite(values[i]))
         {
            throw std::invalid_argument(
               "ReportEmitter::Series: non-finite entry in series '" + name +
               "'.");
         }
      }
      for (auto &entry : series_)
      {
         if (entry.first == name)
         {
            entry.second = values;
            return;
         }
      }
      series_.emplace_back(name, values);
   }

   void WriteJson(std::ostream &os) const
   {
      os.imbue(std::locale::classic());
      os << "{\n";
      os << "  \"schema_version\": \"1\",\n";
      os << "  \"run_id\": " << EscapeString(run_id_) << ",\n";
      os << "  \"status\": " << EscapeString(status_) << ",\n";
      WriteScalarBucket(os, "metadata", metadata_, true);
      WriteScalarBucket(os, "params", params_, true);
      WriteScalarBucket(os, "metrics", metrics_, true);
      WriteTimingBucket(os, true);
      WriteSeriesBucket(os, false);
      os << "}\n";
   }

   std::string ToJsonString() const
   {
      std::ostringstream oss;
      WriteJson(oss);
      return oss.str();
   }

   void WriteFile(const std::string &path) const
   {
      std::ofstream ofs(path, std::ios::out | std::ios::binary | std::ios::trunc);
      if (!ofs.is_open())
      {
         throw std::runtime_error(
            "ReportEmitter::WriteFile: failed to open '" + path + "'.");
      }
      WriteJson(ofs);
      ofs.flush();
      if (!ofs.good())
      {
         throw std::runtime_error(
            "ReportEmitter::WriteFile: failed while writing '" + path + "'.");
      }
   }

private:
   struct Value
   {
      enum class Kind { Bool, Int, Real, Str };

      Kind kind = Kind::Int;
      bool b = false;
      std::int64_t i = 0;
      double d = 0.0;
      std::string s;

      static Value Bool(bool v)
      {
         Value out;
         out.kind = Kind::Bool;
         out.b = v;
         return out;
      }
      static Value Int(std::int64_t v)
      {
         Value out;
         out.kind = Kind::Int;
         out.i = v;
         return out;
      }
      static Value Real(double v)
      {
         Value out;
         out.kind = Kind::Real;
         out.d = v;
         return out;
      }
      static Value Str(std::string v)
      {
         Value out;
         out.kind = Kind::Str;
         out.s = std::move(v);
         return out;
      }
   };

   static void SetScalar(std::vector<std::pair<std::string, Value>> &bucket,
                         const std::string &key,
                         Value value)
   {
      for (auto &entry : bucket)
      {
         if (entry.first == key)
         {
            entry.second = std::move(value);
            return;
         }
      }
      bucket.emplace_back(key, std::move(value));
   }

   void SetTiming(const std::string &stage, double seconds)
   {
      for (auto &entry : timings_)
      {
         if (entry.first == stage)
         {
            entry.second = seconds;
            return;
         }
      }
      timings_.emplace_back(stage, seconds);
   }

   static std::string EscapeString(const std::string &s)
   {
      static const char hex[] = "0123456789abcdef";
      std::string out;
      out.reserve(s.size() + 2);
      out.push_back('"');
      for (unsigned char c : s)
      {
         switch (c)
         {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b";  break;
            case '\f': out += "\\f";  break;
            case '\n': out += "\\n";  break;
            case '\r': out += "\\r";  break;
            case '\t': out += "\\t";  break;
            default:
               if (c < 0x20)
               {
                  out += "\\u00";
                  out.push_back(hex[(c >> 4) & 0x0f]);
                  out.push_back(hex[c & 0x0f]);
               }
               else
               {
                  out.push_back(static_cast<char>(c));
               }
               break;
         }
      }
      out.push_back('"');
      return out;
   }

   static std::string FormatReal(double value)
   {
      if (!std::isfinite(value))
      {
         return "null";
      }
      if (value == 0.0)
      {
         value = 0.0; // Normalize -0.0 to 0.0.
      }
      std::ostringstream oss;
      oss.imbue(std::locale::classic());
      oss << std::setprecision(17) << value;
      return oss.str();
   }

   static void WriteValue(std::ostream &os, const Value &v)
   {
      switch (v.kind)
      {
         case Value::Kind::Bool:
            os << (v.b ? "true" : "false");
            break;
         case Value::Kind::Int:
            os << v.i;
            break;
         case Value::Kind::Real:
            os << FormatReal(v.d);
            break;
         case Value::Kind::Str:
            os << EscapeString(v.s);
            break;
      }
   }

   static void WriteScalarBucket(
      std::ostream &os,
      const char *name,
      const std::vector<std::pair<std::string, Value>> &bucket,
      bool trailing_comma)
   {
      os << "  \"" << name << "\": {";
      if (!bucket.empty())
      {
         os << "\n";
         for (std::size_t i = 0; i < bucket.size(); ++i)
         {
            os << "    " << EscapeString(bucket[i].first) << ": ";
            WriteValue(os, bucket[i].second);
            if (i + 1 < bucket.size())
            {
               os << ",";
            }
            os << "\n";
         }
         os << "  }";
      }
      else
      {
         os << "}";
      }
      os << (trailing_comma ? ",\n" : "\n");
   }

   void WriteTimingBucket(std::ostream &os, bool trailing_comma) const
   {
      os << "  \"timings\": {";
      if (!timings_.empty())
      {
         os << "\n";
         for (std::size_t i = 0; i < timings_.size(); ++i)
         {
            os << "    " << EscapeString(timings_[i].first) << ": "
               << FormatReal(timings_[i].second);
            if (i + 1 < timings_.size())
            {
               os << ",";
            }
            os << "\n";
         }
         os << "  }";
      }
      else
      {
         os << "}";
      }
      os << (trailing_comma ? ",\n" : "\n");
   }

   void WriteSeriesBucket(std::ostream &os, bool trailing_comma) const
   {
      os << "  \"series\": {";
      if (!series_.empty())
      {
         os << "\n";
         for (std::size_t i = 0; i < series_.size(); ++i)
         {
            os << "    " << EscapeString(series_[i].first) << ": [";
            const auto &vals = series_[i].second;
            for (std::size_t j = 0; j < vals.size(); ++j)
            {
               if (j > 0)
               {
                  os << ", ";
               }
               os << FormatReal(vals[j]);
            }
            os << "]";
            if (i + 1 < series_.size())
            {
               os << ",";
            }
            os << "\n";
         }
         os << "  }";
      }
      else
      {
         os << "}";
      }
      os << (trailing_comma ? ",\n" : "\n");
   }

   std::string run_id_;
   std::string status_;
   std::vector<std::pair<std::string, Value>> metadata_;
   std::vector<std::pair<std::string, Value>> params_;
   std::vector<std::pair<std::string, Value>> metrics_;
   std::vector<std::pair<std::string, double>> timings_;
   std::vector<std::pair<std::string, std::vector<double>>> series_;
};

} // namespace ks

#endif // KS_REPORT_EMITTER_HPP
